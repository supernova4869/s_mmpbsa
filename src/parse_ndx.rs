//! The index groups of a run in the program's own model (0-based atom sets).
//!
//! The NDX format itself is read and written by `gmx-rs-tools`, the same code
//! its `trjconv` and `make_ndx` use, so the format has exactly one parser.

use std::collections::BTreeSet;
use std::fmt::{self, Formatter};
use std::path::Path;

#[derive(Clone)]
pub struct IndexGroup {
    pub name: String,
    pub indexes: BTreeSet<usize>,      // starts at 0
}

impl IndexGroup {
    pub fn new(name: &str, index_set: &BTreeSet<usize>) -> IndexGroup {
        IndexGroup { name: name.to_string(), indexes: index_set.to_owned() }
    }
}

impl fmt::Display for IndexGroup {
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        write!(f, "{}, {} atoms", 
            self.name,
            self.indexes.len())
    }
}

#[derive(Clone)]
pub struct Index {
    pub groups: Vec<IndexGroup>,
}

impl Index {
    pub fn new(groups: Vec<IndexGroup>) -> Index {
        Index{ groups }
    }

    /// Reads an index file; `Err` says why when it cannot be read.
    pub fn from<P: AsRef<Path>>(index_file: P) -> Result<Index, String> {
        let path = index_file.as_ref().to_str().ok_or("Index file path is not valid Unicode.")?;
        let groups = gmx_rs_tools::index::read_ndx(path).map_err(|e| e.to_string())?;
        Ok(Index {
            groups: groups.into_iter().map(|g| IndexGroup {
                name: g.name,
                indexes: g.particle_indices.iter().copied().collect(),
            }).collect(),
        })
    }

    pub fn list_groups(&self) {
        for i in 0..self.groups.len() {
            println!("{:>3}): {:<-15}{:>10} atoms", i, self.groups[i].name, self.groups[i].indexes.len())
        }
    }

    pub fn to_ndx<P: AsRef<Path>>(&self, file_name: P) -> Result<(), String> {
        let path = file_name.as_ref().to_str().ok_or("Index file path is not valid Unicode.")?;
        let groups: Vec<gmx_rs_tools::index::IndexGroup> = self.groups.iter()
            .map(|ig| gmx_rs_tools::index::IndexGroup::new(&ig.name, ig.indexes.iter().copied().collect()))
            .collect();
        gmx_rs_tools::index::write_ndx(path, &groups, false, 0).map_err(|e| e.to_string())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 写出的索引文件能原样读回：编号在文件里 1 起，在程序里 0 起。
    #[test]
    fn written_index_file_reads_back() {
        let rec: BTreeSet<usize> = [0usize, 2, 5].into_iter().collect();
        let lig: BTreeSet<usize> = [1usize, 3].into_iter().collect();
        let com: BTreeSet<usize> = rec.union(&lig).copied().collect();
        let ndx = Index::new(vec![
            IndexGroup::new("Complex", &com),
            IndexGroup::new("Ligand", &lig),
        ]);
        let path = std::env::temp_dir().join("s_mmpbsa_ndx_roundtrip_test.ndx");
        ndx.to_ndx(&path).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        // 1-based on disk: Ligand = atoms 2 and 4.
        assert!(text.contains("[ Ligand ]"), "{text}");
        assert!(text.contains("\n   2    4\n"), "{text}");
        let back = Index::from(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        assert_eq!(back.groups.len(), 2);
        assert_eq!(back.groups[0].name, "Complex");
        assert_eq!(back.groups[0].indexes, com);
        assert_eq!(back.groups[1].indexes, lig);
    }

    /// 文件读不了或格式不对时返回 Err，而不是像旧解析器那样 panic。
    #[test]
    fn unreadable_or_malformed_index_is_an_error() {
        assert!(Index::from("no_such_index_file.ndx").is_err());
        let path = std::env::temp_dir().join("s_mmpbsa_ndx_malformed_test.ndx");
        // Atom numbers before the first [ group ] header.
        std::fs::write(&path, "1 2 3\n").unwrap();
        let Err(err) = Index::from(&path) else {
            panic!("a file without a group header must not parse");
        };
        std::fs::remove_file(&path).unwrap();
        assert!(!err.is_empty());
    }
}
