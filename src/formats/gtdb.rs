use std::collections::HashMap;
use std::io::{BufRead, BufReader, Read};

use crate::base::{GeneralTaxonomy, InternalIndex};
use crate::errors::{Error, ErrorKind, TaxonomyResult};
use crate::rank::TaxRank;

/// Read GTDB format into a Taxonomy object out of a `reader`.
///
/// Still somewhat experimental and may not support all GTDB features.
pub fn load<R: Read>(reader: &mut R) -> TaxonomyResult<GeneralTaxonomy> {
    // GTDB lineages start at the domain, so add a root above them for files with more than
    // one domain (e.g. bac120 and ar53 combined).
    let mut tax_names = vec!["root".to_string()];
    // Maps tax name to (index, lineage prefix)
    let mut tax_names_idx: HashMap<String, (InternalIndex, String)> = HashMap::new();
    let mut parent_ids = vec![0];
    let mut tax_ranks = vec![TaxRank::Unspecified];

    for (row_idx, row_result) in BufReader::new(reader).lines().enumerate() {
        let line_num = row_idx + 1;
        let row = row_result?;
        // parts[0] -> accession number
        // parts[1] -> lineage, `;` separated
        let parts: Vec<_> = row.split('\t').collect();
        if parts.len() != 2 {
            return Err(Error::new(ErrorKind::ImportError {
                line: line_num,
                msg: "Expected tab-delimited line with exactly two parts (accession and lineage)"
                    .to_owned(),
            }));
        }
        let lineage: Vec<_> = parts[1].split(';').collect();

        for (i, level) in lineage.iter().enumerate() {
            let curr_prefix = lineage[..i].join(";");
            match tax_names_idx.get(*level) {
                Some((_, prev_prefix)) => {
                    if curr_prefix != *prev_prefix {
                        return Err(Error::new(ErrorKind::ImportError {
                            line: line_num,
                            msg: format!(
                                "Inconsistent lineages for taxon {}: {} != {}",
                                level, curr_prefix, prev_prefix
                            ),
                        }));
                    }
                    continue;
                }
                None => {
                    let tax_rank = match level.get(..3) {
                        Some("d__") => TaxRank::Domain,
                        Some("p__") => TaxRank::Phylum,
                        Some("c__") => TaxRank::Class,
                        Some("o__") => TaxRank::Order,
                        Some("f__") => TaxRank::Family,
                        Some("g__") => TaxRank::Genus,
                        Some("s__") => TaxRank::Species,
                        _ => {
                            return Err(Error::new(ErrorKind::ImportError {
                                line: line_num,
                                msg: format!(
                                    "Taxon {:?} doesn't start with a GTDB rank prefix (d__, p__, c__, o__, f__, g__ or s__)",
                                    level
                                ),
                            }))
                        }
                    };
                    if level.len() == 3 {
                        return Err(Error::new(ErrorKind::ImportError {
                            line: line_num,
                            msg: format!("Taxon {:?} has no name", level),
                        }));
                    }
                    tax_names.push(level.to_string());
                    tax_ranks.push(tax_rank);
                    let idx = tax_names.len() - 1;
                    tax_names_idx.insert(level.to_string(), (idx, curr_prefix));
                    if i > 0 {
                        let parent_id = tax_names_idx.get(lineage[i - 1]).unwrap().0;
                        parent_ids.push(parent_id);
                    } else {
                        parent_ids.push(0);
                    }
                }
            }
        }
    }
    if parent_ids.len() == 1 {
        // no lineages, so only the added root; reject this like an empty file in any other format
        return GeneralTaxonomy::from_arrays(Vec::new(), Vec::new(), None, None, None, None);
    }

    let gt = GeneralTaxonomy::from_arrays(
        tax_names.clone(),
        parent_ids,
        Some(tax_names),
        Some(tax_ranks),
        None,
        None,
    )?;
    gt.validate_uniqueness()?;
    Ok(gt)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::taxonomy::Taxonomy;
    use std::fs::File;

    #[test]
    fn can_load_gtdb_format() {
        let mut file = File::open("tests/data/gtdb_sample.tsv").unwrap();
        let tax = load(&mut file).unwrap();

        let mut tax_id = "d__Bacteria";
        assert_eq!(tax.rank(tax_id).unwrap(), TaxRank::Domain);
        assert_eq!(tax.parent(tax_id).unwrap(), Some(("root", 1.0)));
        assert_eq!(tax.lineage(tax_id).unwrap(), ["d__Bacteria", "root"]);

        tax_id = "c__Bacilli";
        assert_eq!(tax.rank(tax_id).unwrap(), TaxRank::Class);
        assert_eq!(
            tax.lineage(tax_id).unwrap(),
            ["c__Bacilli", "p__Firmicutes", "d__Bacteria", "root"]
        );

        tax_id = "s__Escherichia coli";
        assert_eq!(tax.rank(tax_id).unwrap(), TaxRank::Species);
        assert_eq!(
            tax.lineage(tax_id).unwrap(),
            [
                "s__Escherichia coli",
                "g__Escherichia",
                "f__Enterobacteriaceae",
                "o__Enterobacterales",
                "c__Gammaproteobacteria",
                "p__Proteobacteria",
                "d__Bacteria",
                "root"
            ]
        );
    }

    #[test]
    fn domains_share_a_root() {
        let tsv = "G1\td__Bacteria;p__Firmicutes\nG2\td__Archaea;p__Halobacteriota\n";
        let tax = load(&mut tsv.as_bytes()).unwrap();
        assert_eq!(Taxonomy::<&str>::root(&tax), "root");
        assert_eq!(tax.parent("d__Bacteria").unwrap(), Some(("root", 1.0)));
        assert_eq!(tax.parent("d__Archaea").unwrap(), Some(("root", 1.0)));
    }

    #[test]
    fn empty_taxon_is_an_error() {
        assert!(load(&mut "G1\td__Bacteria;p__Firmicutes;\n".as_bytes()).is_err());
        assert!(load(&mut "G1\td__Bacteria;;p__Firmicutes\n".as_bytes()).is_err());
    }

    #[test]
    fn taxa_need_a_rank_prefix_and_a_name() {
        for taxon in ["x", "ñé", "Unclassified", "x__Foo", "s__"] {
            let tsv = format!("G1\td__Bacteria;{}\n", taxon);
            assert!(load(&mut tsv.as_bytes()).is_err(), "{}", taxon);
        }
    }

    #[test]
    fn invalid_gtdb_format() {
        let mut file = File::open("tests/data/gtdb_invalid.tsv").unwrap();
        assert!(load(&mut file).is_err());
    }

    #[test]
    fn inconsistent_gtdb_taxonomy() {
        let mut file = File::open("tests/data/gtdb_inconsistent.tsv").unwrap();
        assert!(load(&mut file).is_err());
    }
}
