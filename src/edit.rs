use std::collections::HashSet;
use std::fmt::{Debug, Display};
use std::hash::Hash;

use crate::errors::{Error, ErrorKind, TaxonomyResult};
use crate::{GeneralTaxonomy, Taxonomy};

fn check_tax_ids_exist<'t, T>(tax: &'t impl Taxonomy<'t, T>, tax_ids: &[T]) -> TaxonomyResult<()>
where
    T: 't + Clone + Debug + Display + PartialEq,
{
    match tax_ids.iter().find(|&t| !tax.contains(t.clone())) {
        Some(t) => Err(Error::new(ErrorKind::NoSuchTaxId(t.to_string()))),
        None => Ok(()),
    }
}

/// Return a tree with these tax_ids and their children removed.
///
/// Note this uses internal indices so you'll have to convert "string"
/// keys using `to_internal_index` if you have those.
pub fn prune_away<'t, T: 't + Clone + Copy + Debug + Display + Eq + Hash + PartialEq>(
    tax: &'t impl Taxonomy<'t, T>,
    tax_ids: &[T],
) -> TaxonomyResult<GeneralTaxonomy> {
    check_tax_ids_exist(tax, tax_ids)?;
    let mut new_ids = Vec::new();
    let mut parent_ids = Vec::new();
    let mut dists = Vec::new();
    let mut names = Vec::new();
    let mut ranks = Vec::new();
    let mut data = Vec::new();

    let tax_set: HashSet<T> = tax_ids.iter().cloned().collect();
    let mut dropping: u8 = 0;
    let mut cur_lineage = Vec::new();
    for (node, pre) in tax.traverse(tax.root())? {
        if tax_set.contains(&node) {
            if pre {
                dropping += 1;
            } else {
                dropping -= 1;
            }
        }
        if dropping == 0 {
            if pre {
                new_ids.push(node.to_string());
                parent_ids.push(cur_lineage.last().map(|x| x - 1).unwrap_or(0));
                dists.push(tax.parent(node)?.map(|x| x.1).unwrap_or(0.0));
                names.push(tax.name(node)?.to_string());
                ranks.push(tax.rank(node)?);
                data.push((*tax.data(node)?).to_owned());

                cur_lineage.push(new_ids.len());
            } else {
                cur_lineage.pop();
            }
        }
    }
    GeneralTaxonomy::from_arrays(
        new_ids,
        parent_ids,
        Some(names),
        Some(ranks),
        Some(dists),
        Some(data),
    )
}

/// Return a tree containing only the given tax_ids and their parents.
///
/// Note this uses internal indices so you'll have to convert "string"
/// keys using `to_internal_index` if you have those.
pub fn prune_to<'t, T: 't>(
    tax: &'t impl Taxonomy<'t, T>,
    tax_ids: &[T],
    include_children: bool,
) -> TaxonomyResult<GeneralTaxonomy>
where
    T: Clone + Copy + Debug + Display + Eq + Hash + PartialEq,
{
    check_tax_ids_exist(tax, tax_ids)?;
    // the requested nodes (and their descendants, if asked for) are kept separately from their
    // ancestors, so a sibling branch visited after an ancestor isn't mistaken for a descendant
    let mut kept: HashSet<T> = tax_ids.iter().cloned().collect();
    let mut ancestors: HashSet<T> = HashSet::new();
    for (node, pre) in tax.traverse(tax.root())? {
        if let Some((parent_node, _)) = tax.parent(node)? {
            if pre && include_children && kept.contains(&parent_node) {
                kept.insert(node);
            } else if !pre && (kept.contains(&node) || ancestors.contains(&node)) {
                ancestors.insert(parent_node);
            }
        }
    }
    let good_ids: HashSet<T> = kept.union(&ancestors).cloned().collect();

    // create a new taxonomy
    let mut new_ids = Vec::new();
    let mut parent_ids = Vec::new();
    let mut dists = Vec::new();
    let mut names = Vec::new();
    let mut ranks = Vec::new();
    let mut data = Vec::new();

    let mut cur_lineage = Vec::new();
    for (node, pre) in tax.traverse(tax.root())? {
        if pre {
            if good_ids.contains(&node) {
                new_ids.push(node.to_string());
                parent_ids.push(cur_lineage.last().map(|x| x - 1).unwrap_or(0));
                dists.push(tax.parent(node)?.map(|x| x.1).unwrap_or(0.0));
                names.push(tax.name(node)?.to_string());
                ranks.push(tax.rank(node)?);
                data.push((*tax.data(node)?).to_owned());
            }
            cur_lineage.push(new_ids.len());
        } else {
            cur_lineage.pop();
        }
    }

    GeneralTaxonomy::from_arrays(
        new_ids,
        parent_ids,
        Some(names),
        Some(ranks),
        Some(dists),
        Some(data),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::taxonomy::tests::MockTax;

    #[test]
    fn test_prune_away() {
        let tax = MockTax;
        assert_eq!(Taxonomy::len(&tax), 14);

        let pruned = prune_away(&tax, &[135622]).unwrap();
        assert_eq!(Taxonomy::<&str>::len(&pruned), 10);
        assert_eq!(pruned.parent("131567").unwrap().unwrap().0, "1");
    }

    #[test]
    fn prune_cannot_empty_the_taxonomy() {
        assert!(prune_away(&MockTax, &[1]).is_err());
        assert!(prune_to(&MockTax, &[], false).is_err());
    }

    #[test]
    fn check_tax_ids_exist_accepts_known_ids() {
        let tax = MockTax;
        assert!(check_tax_ids_exist(&tax, &[]).is_ok());
        assert!(check_tax_ids_exist(&tax, &[1, 2, 56812]).is_ok());
    }

    #[test]
    fn check_tax_ids_exist_names_the_first_unknown_id() {
        let tax = MockTax;
        let err = check_tax_ids_exist(&tax, &[1, 999, 998]).unwrap_err();
        assert_eq!(err.kind, ErrorKind::NoSuchTaxId("999".to_string()));
    }

    #[test]
    fn check_tax_ids_exist_on_str_ids() {
        let tax = prune_to(&MockTax, &[62322], false).unwrap();
        assert!(check_tax_ids_exist(&tax, &["1", "62322"]).is_ok());
        assert!(check_tax_ids_exist(&tax, &["56812"]).is_err());
    }

    #[test]
    fn prune_unknown_tax_id_is_an_error() {
        let tax = MockTax;
        assert!(prune_away(&tax, &[999]).is_err());
        assert!(prune_to(&tax, &[999], false).is_err());
    }

    #[test]
    fn prune_to_with_children_skips_sibling_branches() {
        // 61598's branch (under 135613) is visited before its sibling branch under 135622
        let pruned = prune_to(&MockTax, &[61598], true).unwrap();
        let mut ids: Vec<&str> = pruned.tax_ids.iter().map(|s| s.as_str()).collect();
        ids.sort_unstable();
        assert_eq!(
            ids,
            vec!["1", "1046", "1224", "1236", "131567", "135613", "2", "53452", "61598", "765909"]
        );
    }

    #[test]
    fn test_prune_to() {
        let tax = MockTax;
        assert_eq!(Taxonomy::len(&tax), 14);

        let pruned = prune_to(&tax, &[62322], true).unwrap();
        assert_eq!(Taxonomy::<&str>::len(&pruned), 9);
        assert_eq!(pruned.parent("131567").unwrap().unwrap().0, "1");
    }
}
