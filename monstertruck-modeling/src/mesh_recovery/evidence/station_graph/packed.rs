//! Contiguous incidence rows. The order and multiplicity of each row are
//! retained, including empty rows, without a heap allocation per incidence.

use std::ops::Index;

pub(super) struct PackedRows {
    offsets: Vec<usize>,
    values: Vec<usize>,
}

impl PackedRows {
    pub(super) fn with_capacity(rows: usize, entries: usize) -> Self {
        let mut offsets = Vec::with_capacity(rows + 1);
        offsets.push(0);
        Self {
            offsets,
            values: Vec::with_capacity(entries),
        }
    }

    pub(super) fn push(&mut self, row: impl IntoIterator<Item = usize>) {
        self.values.extend(row);
        self.offsets.push(self.values.len());
    }

    pub(super) fn from_pairs(
        rows: usize,
        pairs: impl Iterator<Item = (usize, usize)> + Clone,
    ) -> Option<Self> {
        let mut offsets = vec![0_usize; rows.checked_add(1)?];
        for (row, _) in pairs.clone() {
            *offsets.get_mut(row.checked_add(1)?)? += 1;
        }
        for row in 0..rows {
            offsets[row + 1] = offsets[row + 1].checked_add(offsets[row])?;
        }
        let mut values = vec![0; offsets[rows]];
        let mut cursors = offsets[..rows].to_vec();
        for (row, value) in pairs {
            values[cursors[row]] = value;
            cursors[row] += 1;
        }
        Some(Self { offsets, values })
    }

    pub(super) fn transpose_where(
        &self,
        rows: usize,
        keep: impl Fn(usize) -> bool + Clone,
    ) -> Option<Self> {
        Self::from_pairs(
            rows,
            self.iter()
                .enumerate()
                .flat_map(|(id, row)| row.iter().map(move |&entry| (entry, id)))
                .filter(move |&(entry, _)| keep(entry)),
        )
    }

    pub(super) fn get(&self, row: usize) -> Option<&[usize]> {
        self.values
            .get(*self.offsets.get(row)?..*self.offsets.get(row.checked_add(1)?)?)
    }

    pub(super) fn iter(&self) -> impl Iterator<Item = &[usize]> + Clone {
        self.offsets
            .windows(2)
            .map(|pair| &self.values[pair[0]..pair[1]])
    }
}

impl Index<usize> for PackedRows {
    type Output = [usize];

    fn index(&self, row: usize) -> &Self::Output {
        &self.values[self.offsets[row]..self.offsets[row + 1]]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn transpose_preserves_order_duplicates_and_empty_rows()
    -> Result<(), Box<dyn std::error::Error>> {
        let mut table = PackedRows::with_capacity(5, 8);
        for row in [&[2, 0, 2][..], &[], &[4], &[0, 3], &[]] {
            table.push(row.iter().copied());
        }
        let reverse = table.transpose_where(6, |_| true).ok_or("transpose")?;
        assert_eq!(
            reverse.iter().collect::<Vec<_>>(),
            [&[0, 3][..], &[], &[0, 0], &[3], &[2], &[]],
        );
        assert_eq!(reverse.get(6), None);
        let sampled = table
            .transpose_where(6, |id| id == 0 || id == 2)
            .ok_or("filtered transpose")?;
        assert_eq!(
            sampled.iter().collect::<Vec<_>>(),
            [&[0, 3][..], &[], &[0, 0], &[], &[], &[]]
        );
        assert!(table.transpose_where(4, |_| true).is_none());
        Ok(())
    }

    #[test]
    fn unordered_pairs_preserve_incidence_iteration_order() -> Result<(), Box<dyn std::error::Error>>
    {
        let pairs = [(3, 5), (0, 9), (3, 4), (2, 7), (0, 8)];
        let table = PackedRows::from_pairs(5, pairs.into_iter()).ok_or("pairs")?;
        assert_eq!(
            table.iter().collect::<Vec<_>>(),
            [&[9, 8][..], &[], &[7], &[5, 4], &[]],
        );
        assert!(PackedRows::from_pairs(2, pairs.into_iter()).is_none());
        Ok(())
    }
}
