use std::collections::hash_map::DefaultHasher;
use std::collections::HashMap;
use std::hash::{Hash, Hasher};
use std::io::Cursor;
use std::ops::Deref;
use std::str::FromStr;

use pyo3::basic::CompareOp;
use pyo3::create_exception;
use pyo3::exceptions::PyKeyError;
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyBytes, PyDict, PyList, PyType};
use pyo3::IntoPyObjectExt;
use pythonize::depythonize;
use serde::de::DeserializeOwned;
use serde_json::Value;

use crate::base::InternalIndex;
use crate::errors::{Error, ErrorKind, TaxonomyResult};
use crate::json::{JsonDocument, JsonFormat};
use crate::rank::TaxRank;
use crate::Taxonomy as TaxonomyTrait;
use crate::{gtdb, json, ncbi, newick, phyloxml, prune_away, prune_to, GeneralTaxonomy};

create_exception!(taxonomy, TaxonomyError, pyo3::exceptions::PyException);

// Avoid some boilerplate with the error handling
macro_rules! py_try {
    ($call:expr) => {
        $call.map_err(|e| PyErr::new::<TaxonomyError, _>(format!("{}", e)))?
    };
    ($call:expr, $msg:expr) => {
        $call.map_err(|_| PyErr::new::<TaxonomyError, _>($msg.to_owned()))?
    };
}

fn import_error(e: impl std::fmt::Display) -> Error {
    Error::new(ErrorKind::ImportError {
        line: 0,
        msg: e.to_string(),
    })
}

impl JsonDocument for Bound<'_, PyAny> {
    fn take_key(&mut self, key: &str) -> TaxonomyResult<Option<Self>> {
        match self.cast::<PyDict>() {
            Ok(dict) => dict.get_item(key).map_err(import_error),
            Err(_) => Ok(None),
        }
    }

    fn into_array(self) -> Option<Vec<Self>> {
        self.cast::<PyList>().ok().map(|list| list.iter().collect())
    }

    fn deserialize<T: DeserializeOwned>(self) -> TaxonomyResult<T> {
        depythonize(&self).map_err(import_error)
    }
}

fn json_value_to_pyobject(val: &Value) -> Py<PyAny> {
    Python::attach(|py| match val {
        Value::Null => py.None(),
        Value::Bool(b) => b.into_py_any(py).unwrap(),
        Value::Number(n) => {
            if let Some(n1) = n.as_i64() {
                return n1.into_py_any(py).unwrap();
            }
            n.as_f64().unwrap().into_py_any(py).unwrap()
        }
        Value::String(s) => s.into_py_any(py).unwrap(),
        Value::Array(arr) => {
            let pylist = PyList::empty(py);
            for v in arr {
                pylist
                    .append(json_value_to_pyobject(v))
                    .expect("can add items to list");
            }
            pylist.into_any().unbind()
        }
        Value::Object(obj) => {
            let pydict = PyDict::new(py);
            for (key, val) in obj.iter() {
                pydict
                    .set_item(key, json_value_to_pyobject(val))
                    .expect("can add items to dict");
            }
            pydict.into_any().unbind()
        }
    })
}

/// The data returned when looking up a taxonomy by id or by name
#[pyclass]
#[derive(Debug, Clone, Eq, PartialEq)]
pub struct TaxonomyNode {
    #[pyo3(get)]
    id: String,
    #[pyo3(get)]
    name: String,
    #[pyo3(get)]
    parent: Option<String>,
    #[pyo3(get)]
    rank: String,
    // Ideally this would be private
    extra: HashMap<String, Value>,
}

#[pymethods]
impl TaxonomyNode {
    fn __hash__(&self) -> u64 {
        let mut hasher = DefaultHasher::new();
        self.id.hash(&mut hasher);
        self.name.hash(&mut hasher);
        self.parent.hash(&mut hasher);
        self.rank.hash(&mut hasher);
        // `extra`'s key order varies between equal nodes, so hash it in sorted order
        let mut keys: Vec<&String> = self.extra.keys().collect();
        keys.sort_unstable();
        for key in keys {
            key.hash(&mut hasher);
            self.extra[key].to_string().hash(&mut hasher);
        }
        hasher.finish()
    }

    fn __richcmp__(&self, other: PyRef<TaxonomyNode>, op: CompareOp) -> PyResult<Py<PyAny>> {
        let py = other.py();
        match op {
            CompareOp::Eq => (self == other.deref()).into_py_any(py),
            CompareOp::Ne => (self != other.deref()).into_py_any(py),
            _ => Ok(py.NotImplemented()),
        }
    }

    fn __getitem__(&self, obj: &Bound<'_, PyAny>, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let key: &str = obj.extract()?;
        match key {
            "id" => self.id.as_str().into_py_any(py),
            "name" => self.name.as_str().into_py_any(py),
            "parent" => self.parent.as_deref().into_py_any(py),
            "rank" => self.rank.as_str().into_py_any(py),
            _ => {
                if self.extra.contains_key(key) {
                    Ok(json_value_to_pyobject(self.extra.get(key).unwrap()))
                } else {
                    return Err(PyKeyError::new_err(format!("Key {} not found", key)));
                }
            }
        }
    }

    fn __repr__(&self) -> PyResult<String> {
        Ok(format!(
            "<TaxonomyNode (id=\"{}\" rank=\"{}\" name=\"{}\")>",
            self.id, self.rank, self.name
        ))
    }
}

/// The Taxonomy object provides the primary interface for exploring a
/// biological taxonomy.
#[pyclass]
#[derive(Debug, Clone)]
pub struct Taxonomy {
    tax: GeneralTaxonomy,
}

/// Some private fns we don't want to share in Python but that make the Python code easier to
/// write
impl Taxonomy {
    pub(crate) fn as_node(&self, tax_id: &str) -> PyResult<TaxonomyNode> {
        let idx = py_try!(self.tax.to_internal_index(tax_id));
        self.as_node_at(idx)
    }

    fn as_node_at(&self, idx: InternalIndex) -> PyResult<TaxonomyNode> {
        let tax = &self.tax;
        let name = py_try!(tax.name(idx));
        let rank = py_try!(tax.rank(idx)).to_string();
        let parent = match py_try!(tax.parent(idx)) {
            Some((p, _)) => Some(py_try!(tax.from_internal_index(p)).to_string()),
            None => None,
        };
        let extra = py_try!(tax.data(idx));

        Ok(TaxonomyNode {
            id: py_try!(tax.from_internal_index(idx)).to_string(),
            name: name.to_string(),
            rank,
            extra: (*extra).to_owned(),
            parent,
        })
    }

    fn child_indices(&self, tax_id: &str) -> PyResult<Vec<InternalIndex>> {
        let idx = py_try!(self.tax.to_internal_index(tax_id));
        Ok(py_try!(self.tax.children(idx)))
    }

    fn lineage_indices(&self, tax_id: &str) -> PyResult<Vec<InternalIndex>> {
        let idx = py_try!(self.tax.to_internal_index(tax_id));
        Ok(py_try!(self.tax.lineage(idx)))
    }

    fn descendant_indices(&self, tax_id: &str) -> PyResult<Vec<InternalIndex>> {
        let idx = py_try!(self.tax.to_internal_index(tax_id));
        Ok(py_try!(self.tax.descendants(idx)))
    }
}

#[pymethods]
impl Taxonomy {
    /// Taxonomy(root_id: str = "1", root_name: str = "root", root_rank: str = "no rank")
    /// --
    ///
    /// Create a taxonomy with only a root node. Add nodes to it with `add_node`.
    #[new]
    #[pyo3(signature = (root_id="1", root_name="root", root_rank="no rank"))]
    fn new(root_id: &str, root_name: &str, root_rank: &str) -> PyResult<Taxonomy> {
        let rank = py_try!(TaxRank::from_str(root_rank), "Rank could not be understood");
        let tax = py_try!(GeneralTaxonomy::from_arrays(
            vec![root_id.to_string()],
            vec![0],
            Some(vec![root_name.to_string()]),
            Some(vec![rank]),
            None,
            None,
        ));
        Ok(Taxonomy { tax })
    }

    /// from_gtdb(cls, value: str)
    /// --
    ///
    /// Load a Taxonomy from a GTDB-encoded string.
    #[classmethod]
    fn from_gtdb(_cls: &Bound<'_, PyType>, value: &str) -> PyResult<Taxonomy> {
        let mut c = Cursor::new(value);
        let tax = py_try!(gtdb::load(&mut c));
        Ok(Taxonomy { tax })
    }

    /// from_json(cls, value: str, /, json_pointer: str)
    /// --
    ///
    /// Load a Taxonomy from a JSON-encoded string. The format can either be
    /// of the tree or node_link_data types and will be automatically detected.
    /// If `path` is specified, the JSON will be traversed to that sub-object
    /// before being parsed as a taxonomy. `path` has to be a valid JSON path string.
    #[classmethod]
    #[pyo3(signature = (value, json_pointer=None))]
    fn from_json(
        _cls: &Bound<'_, PyType>,
        value: &str,
        json_pointer: Option<&str>,
    ) -> PyResult<Taxonomy> {
        let mut c = Cursor::new(value);
        let tax = py_try!(json::load(&mut c, json_pointer));
        Ok(Taxonomy { tax })
    }

    /// from_dict(cls, value: dict)
    /// --
    ///
    /// Load a Taxonomy from an already-parsed JSON object (a `dict` in the tree or node-link
    /// format), without serializing it to a JSON string first.
    #[classmethod]
    fn from_dict(_cls: &Bound<'_, PyType>, value: &Bound<'_, PyDict>) -> PyResult<Taxonomy> {
        let tax = py_try!(json::load_document(value.as_any().clone()));
        Ok(Taxonomy { tax })
    }

    /// from_newick(cls, value: str)
    /// --
    ///
    /// Load a Taxonomy from a Newick-encoded string. Node labels are stored as names; each
    /// node's tax ID is its 1-based position in the tree (the root is "1").
    #[classmethod]
    fn from_newick(_cls: &Bound<'_, PyType>, value: &str) -> PyResult<Taxonomy> {
        let mut c = Cursor::new(value);
        let tax = py_try!(newick::load(&mut c));
        Ok(Taxonomy { tax })
    }

    /// from_ncbi(cls, dump_dir: str)
    /// --
    ///
    /// Load a Taxonomy from a directory.
    /// The directory must contain the `nodes.dmp` and `names.dmp` files.
    #[classmethod]
    fn from_ncbi(_cls: &Bound<'_, PyType>, dump_dir: &str) -> PyResult<Taxonomy> {
        let tax = py_try!(ncbi::load(dump_dir));
        Ok(Taxonomy { tax })
    }

    /// from_phyloxml(cls, value: str)
    /// --
    ///
    /// Load a Taxonomy from a PhyloXML-encoded string.
    ///
    /// Experimental.
    #[classmethod]
    fn from_phyloxml(_cls: &Bound<'_, PyType>, value: &str) -> PyResult<Taxonomy> {
        let mut c = Cursor::new(value);
        let tax = py_try!(phyloxml::load(&mut c));
        Ok(Taxonomy { tax })
    }

    /// clone(self)
    /// --
    ///
    /// Clone the current taxonomy
    pub fn clone(&self) -> Taxonomy {
        Clone::clone(self)
    }

    /// to_json_tree(self)
    /// --
    ///
    /// Export a Taxonomy as a JSON-encoded byte string in a tree format
    fn to_json_tree(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let mut bytes = Vec::new();
        py_try!(json::save::<_, &str, _>(
            &mut bytes,
            &self.tax,
            JsonFormat::Tree,
            None
        ));
        Ok(PyBytes::new(py, &bytes).into_any().unbind())
    }

    /// to_json_node_links(self)
    /// --
    ///
    /// Export a Taxonomy as a JSON-encoded byte string in a node link format
    fn to_json_node_links(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let mut bytes = Vec::new();
        py_try!(json::save::<_, &str, _>(
            &mut bytes,
            &self.tax,
            JsonFormat::NodeLink,
            None
        ));
        Ok(PyBytes::new(py, &bytes).into_any().unbind())
    }

    /// to_ncbi(self, output_dir: str)
    /// --
    ///
    /// Export a Taxonomy to NCBI format files (nodes.dmp and names.dmp).
    /// The output directory will be created if it doesn't exist.
    ///
    /// Args:
    ///     output_dir: Path to the directory where nodes.dmp and names.dmp will be written
    fn to_ncbi(&self, output_dir: &str) -> PyResult<()> {
        py_try!(ncbi::save::<&str, _, _>(&self.tax, output_dir));
        Ok(())
    }

    /// to_newick(self)
    /// --
    ///
    /// Export a Taxonomy as a Newick-encoded byte string, labelling each node with its name
    /// (whitespace replaced with underscores).
    fn to_newick(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let mut bytes = Vec::new();
        py_try!(newick::save(
            &mut bytes,
            &self.tax,
            Some(TaxonomyTrait::<&str>::root(&self.tax))
        ));
        Ok(PyBytes::new(py, &bytes).into_any().unbind())
    }

    /// node(self, tax_id: str) -> Optional[TaxonomyNode]
    /// --
    ///
    /// Find a node by its id. Returns `None` if not found
    fn node(&self, tax_id: &str) -> Option<TaxonomyNode> {
        self.as_node(tax_id).ok()
    }

    /// find_all_by_name(self, name: str) -> List[TaxonomyNode]
    /// --
    ///
    /// Find a node by its name, Raises an exception if not found.
    fn find_all_by_name(&self, name: &str) -> PyResult<Vec<TaxonomyNode>> {
        let res = self
            .tax
            .find_all_by_name(name)
            .into_iter()
            .map(|tax_id| self.as_node(tax_id))
            .collect::<PyResult<Vec<TaxonomyNode>>>()?;
        Ok(res)
    }

    /// parent_with_distance(self, tax_id: str, /, at_rank: str)
    /// --
    ///
    /// Return the immediate parent taxonomy node of the node id provided and the distance to it
    ///
    /// If `at_rank` is provided, scan all the nodes in the node's lineage and return
    /// the parent id at that rank.
    #[pyo3(signature = (tax_id, at_rank=None))]
    fn parent_with_distance(
        &self,
        tax_id: &str,
        at_rank: Option<&str>,
    ) -> PyResult<(Option<TaxonomyNode>, Option<f32>)> {
        let parent = if let Some(rank) = at_rank {
            if let Ok(rank) = TaxRank::from_str(rank) {
                py_try!(self.tax.parent_at_rank(tax_id, rank))
            } else {
                return Err(PyErr::new::<TaxonomyError, _>(format!(
                    "Rank {} could not be understood",
                    rank
                )));
            }
        } else {
            py_try!(self.tax.parent(tax_id))
        };

        match parent {
            Some((id, distance)) => Ok((Some(self.as_node(id)?), Some(distance))),
            None => Ok((None, None)),
        }
    }

    /// parent(self, tax_id: str, /, at_rank: str)
    /// --
    ///
    /// Return the immediate parent taxonomy node of the node id provided.
    ///
    /// If `at_rank` is provided, scan all the nodes in the node's lineage and return
    /// the parent id at that rank.
    #[pyo3(signature = (tax_id, at_rank=None))]
    fn parent(&self, tax_id: &str, at_rank: Option<&str>) -> PyResult<Option<TaxonomyNode>> {
        let (node, _) = self.parent_with_distance(tax_id, at_rank)?;
        Ok(node)
    }

    /// children(self, tax_id: str)
    /// --
    ///
    /// Return a list of direct child taxonomy nodes from the node id provided.
    fn children(&self, tax_id: &str) -> PyResult<Vec<TaxonomyNode>> {
        let res = self
            .child_indices(tax_id)?
            .into_iter()
            .map(|idx| self.as_node_at(idx))
            .collect::<PyResult<Vec<TaxonomyNode>>>()?;
        Ok(res)
    }

    /// child_ids(self, tax_id: str)
    /// --
    ///
    /// Return a list of the IDs of the direct child taxonomy nodes from the node id provided.
    fn child_ids(&self, tax_id: &str) -> PyResult<Vec<String>> {
        let res = self
            .child_indices(tax_id)?
            .into_iter()
            .map(|idx| self.tax.tax_ids[idx].clone())
            .collect();
        Ok(res)
    }

    /// descendants(self, tax_id: str)
    /// --
    ///
    /// Return a list of all taxonomy nodes below the node id provided, not including that
    /// node itself, in depth-first order: each node comes before all of its own descendants.
    fn descendants(&self, tax_id: &str) -> PyResult<Vec<TaxonomyNode>> {
        let res = self
            .descendant_indices(tax_id)?
            .into_iter()
            .map(|idx| self.as_node_at(idx))
            .collect::<PyResult<Vec<TaxonomyNode>>>()?;
        Ok(res)
    }

    /// descendant_ids(self, tax_id: str)
    /// --
    ///
    /// Return a list of the IDs of all taxonomy nodes below the node id provided, not
    /// including that node itself, in depth-first order: each node comes before all of its own
    /// descendants.
    fn descendant_ids(&self, tax_id: &str) -> PyResult<Vec<String>> {
        let res = self
            .descendant_indices(tax_id)?
            .into_iter()
            .map(|idx| self.tax.tax_ids[idx].clone())
            .collect();
        Ok(res)
    }

    /// lineage(self, tax_id: str)
    /// --
    ///
    /// Return a list of the node id provided and all of its parent taxonomy nodes, ordered
    /// from that node (first) up to the root (last).
    fn lineage(&self, tax_id: &str) -> PyResult<Vec<TaxonomyNode>> {
        let res = self
            .lineage_indices(tax_id)?
            .into_iter()
            .map(|idx| self.as_node_at(idx))
            .collect::<PyResult<Vec<TaxonomyNode>>>()?;
        Ok(res)
    }

    /// lineage_ids(self, tax_id: str)
    /// --
    ///
    /// Return a list of the IDs of the node id provided and all of its parent taxonomy nodes,
    /// ordered from that node (first) up to the root (last).
    fn lineage_ids(&self, tax_id: &str) -> PyResult<Vec<String>> {
        let res = self
            .lineage_indices(tax_id)?
            .into_iter()
            .map(|idx| self.tax.tax_ids[idx].clone())
            .collect();
        Ok(res)
    }

    /// internal_index(self, tax_id: str)
    /// --
    ///
    /// Return the internal integer ID generated by the taxonomy library
    fn internal_index(&self, tax_id: &str) -> PyResult<usize> {
        let internal_index = py_try!(self.tax.to_internal_index(tax_id));
        Ok(internal_index)
    }

    /// parents(self, tax_id: str)
    /// --
    ///
    /// Return a list of all the parent taxonomy nodes of the node id provided.
    /// It is equivalent to `lineage` except it doesn't include itself
    fn parents(&self, tax_id: &str) -> PyResult<Vec<TaxonomyNode>> {
        let mut lineage = self.lineage(tax_id)?;
        lineage.drain(..1);
        Ok(lineage)
    }

    /// lca(self, id1: str, id2: str)
    /// --
    ///
    /// Return the lowest common ancestor of two taxonomy nodes.
    fn lca(&self, id1: &str, id2: &str) -> PyResult<TaxonomyNode> {
        let lca_id = py_try!(self.tax.lca(id1, id2));
        self.as_node(lca_id)
    }

    /// prune(self, keep: List[str], remove: List[str])
    /// --
    ///
    /// Return a copy of the taxonomy containing:
    ///  - only the nodes in `keep` and their parents if provided
    ///  - all of the nodes except those in remove and their children if provided
    #[pyo3(signature = (keep=None, remove=None))]
    fn prune(&self, keep: Option<Vec<String>>, remove: Option<Vec<String>>) -> PyResult<Taxonomy> {
        if let (Some(k), Some(r)) = (&keep, &remove) {
            if let Some(tax_id) = r.iter().find(|t| k.contains(t)) {
                return Err(PyErr::new::<TaxonomyError, _>(format!(
                    "Tax ID {} is in both keep and remove",
                    tax_id
                )));
            }
        }
        // always rebuild through prune_to / prune_away, even with nothing to remove, so the
        // result is built the same way whatever the arguments
        let keep: Option<Vec<&str>> = keep
            .as_ref()
            .map(|k| k.iter().map(|s| s.as_str()).collect());
        let remove: Option<Vec<&str>> = remove
            .as_ref()
            .map(|r| r.iter().map(|s| s.as_str()).collect());
        let tax = match (keep, remove) {
            (Some(k), Some(r)) => {
                let kept = py_try!(prune_to(&self.tax, &k, false));
                // `remove` is applied after `keep`, so its IDs have to survive `keep`
                if let Some(tax_id) = r
                    .iter()
                    .find(|&&t| self.tax.contains(t) && !kept.contains(t))
                {
                    return Err(PyErr::new::<TaxonomyError, _>(format!(
                        "Tax ID {} in remove was already pruned by keep",
                        tax_id
                    )));
                }
                py_try!(prune_away(&kept, &r))
            }
            (Some(k), None) => py_try!(prune_to(&self.tax, &k, false)),
            (None, r) => py_try!(prune_away(&self.tax, &r.unwrap_or_default())),
        };
        Ok(Taxonomy { tax })
    }

    /// remove_node(self, tax_id: str)
    /// --
    ///
    /// Remove the node from the tree.
    fn remove_node(&mut self, tax_id: &str) -> PyResult<()> {
        py_try!(self.tax.remove(tax_id));
        Ok(())
    }

    /// add_node(self, parent_id: str, tax_id: str, name: str, rank: str)
    /// --
    ///
    /// Add a new node to the tree at the parent provided.
    fn add_node(&mut self, parent_id: &str, tax_id: &str, name: &str, rank: &str) -> PyResult<()> {
        if self.tax.contains(tax_id) {
            return Err(PyErr::new::<TaxonomyError, _>(format!(
                "A node with tax id {} already exists",
                tax_id
            )));
        }
        let rank = py_try!(TaxRank::from_str(rank), "Rank could not be understood");
        py_try!(self.tax.add(parent_id, tax_id));
        let idx = self.tax.tax_ids.len() - 1;
        self.tax.names[idx] = name.to_string();
        self.tax.ranks[idx] = rank;
        Ok(())
    }

    /// edit_node(self, tax_id: str, /, name: str, rank: str, parent_id: str, parent_dist: float)
    /// --
    ///
    /// Edit properties on a taxonomy node.
    #[pyo3(signature = (tax_id, name=None, rank=None, parent_id=None, parent_distance=None))]
    fn edit_node(
        &mut self,
        tax_id: &str,
        name: Option<&str>,
        rank: Option<&str>,
        parent_id: Option<&str>,
        parent_distance: Option<f32>,
    ) -> PyResult<()> {
        // check everything before changing anything, so a failed edit leaves the node as it was
        let idx = py_try!(self.tax.to_internal_index(tax_id));
        let rank = match rank {
            Some(r) => Some(py_try!(
                TaxRank::from_str(r),
                "Rank could not be understood"
            )),
            None => None,
        };
        if (parent_id.is_some() || parent_distance.is_some())
            && tax_id == TaxonomyTrait::<&str>::root(&self.tax)
        {
            return Err(PyErr::new::<TaxonomyError, _>("Root cannot have a parent"));
        }
        if let Some(p) = parent_id {
            let lineage = py_try!(self.tax.lineage(p), "New parent has bad lineage?");
            if lineage.contains(&tax_id) {
                return Err(PyErr::new::<TaxonomyError, _>(
                    "Node can not be moved to its child",
                ));
            }
        }

        if let Some(r) = rank {
            self.tax.ranks[idx] = r;
        }
        if let Some(n) = name {
            self.tax.names[idx] = n.to_string();
        }
        if let Some(p) = parent_id {
            let old_parent_idx = self.tax.parent_ids[idx];
            let new_parent_idx = py_try!(self.tax.to_internal_index(p));

            // update id to parent_id
            self.tax.parent_ids[idx] = new_parent_idx;

            // remove current node from children lookup for old parent
            let removal_index = self.tax.children_lookup[old_parent_idx]
                .binary_search(&idx)
                .unwrap();
            self.tax.children_lookup[old_parent_idx].remove(removal_index);

            self.tax.children_lookup[old_parent_idx].sort_unstable();

            // add idx as a child of new parent idx
            self.tax.children_lookup[new_parent_idx].push(idx);
            self.tax.children_lookup[new_parent_idx].sort_unstable();
        }

        if let Some(p) = parent_distance {
            self.tax.parent_distances[idx] = p;
        }

        Ok(())
    }

    #[getter]
    fn root(&self) -> TaxonomyNode {
        let key: &str = self.tax.root();
        self.as_node(key).unwrap()
    }

    fn __repr__(&self) -> PyResult<String> {
        Ok(format!(
            "<Taxonomy ({} nodes)>",
            TaxonomyTrait::<InternalIndex>::len(&self.tax)
        ))
    }

    fn __len__(&self) -> PyResult<usize> {
        Ok(TaxonomyTrait::<InternalIndex>::len(&self.tax))
    }

    // TODO: way to set name and rank
    // TODO: also way to set parent and parent distance?

    fn __getitem__(&self, tax_id: &str) -> PyResult<TaxonomyNode> {
        self.as_node(tax_id)
    }

    fn __delitem__(&mut self, tax_id: &str) -> PyResult<()> {
        Ok(py_try!(self.tax.remove(tax_id)))
    }

    fn __contains__(&self, tax_id: &str) -> PyResult<bool> {
        Ok(self.tax.contains(tax_id))
    }

    fn __iter__(slf: PyRefMut<Self>, py: Python<'_>) -> PyResult<TaxonomyIterator> {
        let root = slf.tax.root();
        let root_idx = slf.tax.to_internal_index(root).unwrap();
        Ok(TaxonomyIterator {
            t: slf.into_py_any(py)?,
            nodes_left: vec![root_idx],
            visited_nodes: Vec::new(),
        })
    }
}

#[pyclass]
pub struct TaxonomyIterator {
    t: Py<PyAny>,
    visited_nodes: Vec<usize>,
    nodes_left: Vec<usize>,
}

#[pymethods]
impl TaxonomyIterator {
    fn __iter__(slf: PyRef<Self>) -> PyRef<Self> {
        slf
    }

    fn __next__(mut slf: PyRefMut<Self>, py: Python<'_>) -> PyResult<Option<String>> {
        let traverse_preorder = true;
        loop {
            if slf.nodes_left.is_empty() {
                return Ok(None);
            }

            let cur_node = *slf.nodes_left.last().unwrap();
            let node_visited = {
                let last_visited = slf.visited_nodes.last();
                Some(&cur_node) == last_visited
            };
            let node = if node_visited {
                slf.visited_nodes.pop();
                slf.nodes_left.pop().unwrap() // postorder
            } else {
                slf.visited_nodes.push(cur_node);
                let tax: PyRef<Taxonomy> = slf.t.extract(py)?;
                let cur_node_str = tax.tax.from_internal_index(cur_node).unwrap();
                let children = tax
                    .tax
                    .children(cur_node_str)
                    .map_err(|e| PyErr::new::<TaxonomyError, _>(format!("{}", e)))?;
                let children: Vec<_> = children
                    .into_iter()
                    .map(|c| tax.tax.to_internal_index(c).unwrap())
                    .collect();
                // drop the reference to tax, we don't need it anymore
                drop(tax);
                if !children.is_empty() {
                    slf.nodes_left.extend(children.into_iter().rev());
                }
                cur_node // preorder
            };
            if node_visited != traverse_preorder {
                let tax: PyRef<Taxonomy> = slf.t.extract(py)?;
                return Ok(Some(
                    tax.tax
                        .from_internal_index(node)
                        .map_err(|e| PyErr::new::<TaxonomyError, _>(format!("{}", e)))?
                        .to_string(),
                ));
            }
        }
    }
}

/// The taxonomy module
#[pymodule]
fn taxonomy(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Taxonomy>()?;
    m.add_class::<TaxonomyNode>()?;
    m.add("TaxonomyError", m.py().get_type::<TaxonomyError>())?;

    Ok(())
}
