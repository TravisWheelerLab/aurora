use std::io::{self};

use itertools::Itertools;
use thiserror::Error;

use crate::{
    alphabet::UTF8_TO_DIGITAL_NUCLEOTIDE,
    balanced_tree::{AVLIndexSet, SetInsert},
    substitution_matrix::{SubstitutionMatrix, SubstitutionMatrixCreator},
};

/// A simple Vec-based map that facilitates mapping
/// between usize keys and type <T> values
/// use avl index tree for O(n log n) value based lookup.
/// key lookup is constant.
pub struct VecMap<T: std::cmp::Ord> {
    values: Vec<T>,
    tree: AVLIndexSet<usize>,
}

impl<I: std::cmp::Ord> FromIterator<I> for VecMap<I> {
    fn from_iter<T: IntoIterator<Item = I>>(iter: T) -> Self {
        let mut new_self = VecMap::new();
        for val in iter {
            new_self.insert(val);
        }
        new_self
    }
}

impl<T: std::cmp::Ord> VecMap<T> {
    pub fn new() -> Self {
        Self {
            values: vec![],
            tree: AVLIndexSet::new(),
        }
    }

    pub fn values(&self) -> std::slice::Iter<'_, T> {
        self.values.iter()
    }

    /// Inserts the value and returns the key. If the
    /// value was already in the VecMap, return the key.
    pub fn insert(&mut self, value: T) -> usize {
        match self.tree.add(|idx| self.values[idx].cmp(&value)).unwrap() {
            SetInsert::Found(idx) => idx,
            SetInsert::New(new_idx) => {
                self.values.push(value);
                new_idx
            }
        }
    }

    pub fn get(&self, key: usize) -> &T {
        debug_assert!(key < self.values.len(), "invalid key: {key}");
        &self.values[key]
    }

    #[allow(unused)]
    pub fn get_optional(&self, key: usize) -> Option<&T> {
        self.values.get(key)
    }

    #[allow(dead_code)]
    pub fn contains(&self, value: &T) -> bool {
        self.key(value).is_some()
    }

    pub fn size(&self) -> usize {
        self.values.len()
    }

    pub fn capacity(&self) -> usize {
        self.values.capacity()
    }

    /// Get the key associated with the value.
    pub fn key(&self, value: &T) -> Option<usize> {
        self.tree.search(|idx| self.values[idx].cmp(value))
    }
}

impl VecMap<SubstitutionMatrix> {
    pub fn key_by_name(&self, name: &str, creator: SubstitutionMatrixCreator) -> Option<usize> {
        // This is valid because substitution matricies are only compared by name....
        self.tree.search(|idx| {
            let val = &self.values[idx];
            val.creator
                .cmp(&creator)
                .then_with(|| val.name.as_str().cmp(name))
        })
    }

    #[allow(dead_code)]
    pub fn contains_by_name(&self, name: &str, creator: SubstitutionMatrixCreator) -> bool {
        self.key_by_name(name, creator).is_some()
    }
}

impl<T: std::cmp::Ord + std::fmt::Debug> std::fmt::Debug for VecMap<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        (0..self.size()).for_each(|key| {
            writeln!(f, "{key}: {:?}", self.values[key]).unwrap();
        });
        Ok(())
    }
}

#[derive(Error, Debug)]
#[error("unknown byte: {0}")]
pub struct InvalidByte(u8);

pub fn utf8_to_digital_nucleotides(data: impl Iterator<Item = u8>) -> Result<Vec<u8>, InvalidByte> {
    data.map(|byte| {
        UTF8_TO_DIGITAL_NUCLEOTIDE
            .get(&byte)
            .copied()
            .ok_or_else(|| InvalidByte(byte))
    })
    .collect()
}

pub trait StrSliceExt {
    fn try_to_digital_nucleotides(self) -> Result<Vec<u8>, InvalidByte>;
}

impl StrSliceExt for &str {
    fn try_to_digital_nucleotides(self) -> Result<Vec<u8>, InvalidByte> {
        utf8_to_digital_nucleotides(self.as_bytes().iter().copied())
    }
}

pub fn read_non_empty_lines(
    readable: impl io::BufRead,
) -> impl Iterator<Item = io::Result<(usize, String)>> {
    readable
        .lines()
        .enumerate()
        .map(|(lineno, v)| match v {
            Ok(s) => Ok((lineno + 1, s)),
            Err(e) => Err(e),
        })
        .filter_ok(|(_lineno, s)| !s.trim().is_empty())
}
