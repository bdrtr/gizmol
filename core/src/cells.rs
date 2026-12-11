//! Points hashed into cubic cells, so what is near a place is looked for in the 27 cells around it
//! and not among all of them: linear in the points, not quadratic. What bonds and hydrogen bonds
//! share.

/// A cell, by its place along each axis.
type Cell = [i32; 3];

/// Points in cells of one width, by their index.
///
/// The cells are put in as many buckets as there are points, or somewhat more, and the points are
/// one list, a bucket's after another's. A cell's bucket is next to that of the cell above it, so the
/// 27 around a place are in nine places of the memory, not in 27: for a structure of a million atoms,
/// waiting for the memory is what takes long.
pub(crate) struct Cells {
    width: f64,
    /// Where each bucket's points begin in `points`, and at last where they all end.
    starts: Vec<u32>,
    /// The points in their order, each with its cell: one bucket may be of several.
    points: Vec<(Cell, u32)>,
}

impl Cells {
    /// `positions` in cells `width` wide. A position with a coordinate that is not finite is in
    /// none, and so near nothing.
    pub fn new(positions: impl IntoIterator<Item = [f64; 3]>, width: f64) -> Cells {
        let placed: Vec<(Cell, u32)> = positions
            .into_iter()
            .zip(0..)
            .filter(|(p, _)| p.iter().all(|v| v.is_finite()))
            .map(|(p, i)| (cell(p, width), i))
            .collect();
        let buckets = placed.len().next_power_of_two();
        // Where each bucket ends, then, as it is filled from its end, where it begins.
        let mut starts = vec![0u32; buckets + 1];
        for (cell, _) in &placed {
            starts[bucket(*cell, buckets)] += 1;
        }
        let mut end = 0;
        for start in &mut starts {
            end += *start;
            *start = end;
        }
        let mut points = vec![([0; 3], 0); placed.len()];
        for point in placed.into_iter().rev() {
            let start = &mut starts[bucket(point.0, buckets)];
            *start -= 1;
            points[*start as usize] = point;
        }
        Cells {
            width,
            starts,
            points,
        }
    }

    /// The points that may be within the cells' width of `p`: every one that is, and others of the
    /// 27 cells around it, for the caller to measure. None for a `p` that is not finite.
    pub fn near(&self, p: [f64; 3]) -> impl Iterator<Item = u32> + '_ {
        let around = p.iter().all(|v| v.is_finite()).then(|| {
            let [x, y, z] = cell(p, self.width);
            (0..27).map(move |k| {
                let [dx, dy, dz] = [k / 9 - 1, k / 3 % 3 - 1, k % 3 - 1];
                // (round to the other end beyond the last cell there is, where nothing is near)
                [x.wrapping_add(dx), y.wrapping_add(dy), z.wrapping_add(dz)]
            })
        });
        around.into_iter().flatten().flat_map(|cell| {
            let bucket = bucket(cell, self.starts.len() - 1);
            let [from, to] = [self.starts[bucket], self.starts[bucket + 1]];
            let points = &self.points[from as usize..to as usize];
            let of_it = points.iter().filter(move |(of, _)| *of == cell);
            of_it.map(|&(_, i)| i)
        })
    }
}

fn cell(p: [f64; 3], width: f64) -> Cell {
    p.map(|v| (v / width).floor() as i32)
}

/// Which of `buckets`, a power of two, `cell` is in: those of one column, along z, one after another.
fn bucket([x, y, z]: Cell, buckets: usize) -> usize {
    let mixed = (x as u32).wrapping_mul(0x9E37_79B1) ^ (y as u32).wrapping_mul(0x85EB_CA77);
    let column = (mixed ^ (mixed >> 15)).wrapping_mul(0xC2B2_AE3D);
    (column ^ (column >> 13)).wrapping_add(z as u32) as usize & (buckets - 1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_point_within_the_width_is_near_and_none_that_is_not_finite() {
        // Points along the diagonal through zero, so cells on both sides of it are crossed.
        let mut points: Vec<[f64; 3]> = (-20..20).map(|i| [f64::from(i) * 0.3; 3]).collect();
        points.push([f64::NAN, 0.0, 0.0]);
        let cells = Cells::new(points.iter().copied(), 1.1);
        for p in &points[..40] {
            let near: Vec<u32> = cells.near(*p).collect();
            for (j, q) in points.iter().enumerate() {
                if crate::model::distance(*p, *q) <= 1.1 {
                    assert!(near.contains(&(j as u32)), "{p:?} {q:?}");
                }
            }
            assert!(!near.contains(&40) && near.len() < 40);
        }
        assert_eq!(cells.near(points[40]).count(), 0);
    }
}
