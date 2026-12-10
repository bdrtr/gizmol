//! Points hashed into cubic cells, so what is near a place is looked for in the 27 cells around it
//! and not among all of them: linear in the points, not quadratic. What bonds and hydrogen bonds
//! share.

use std::collections::HashMap;

/// Points in cells of one width, by their index.
pub(crate) struct Cells {
    width: f64,
    points: HashMap<[i64; 3], Vec<u32>>,
}

impl Cells {
    /// `positions` in cells `width` wide. A position with a coordinate that is not finite is in
    /// none, and so near nothing.
    pub fn new(positions: impl IntoIterator<Item = [f64; 3]>, width: f64) -> Cells {
        let mut points: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
        for (i, p) in positions.into_iter().enumerate() {
            if p.iter().all(|v| v.is_finite()) {
                points.entry(key(p, width)).or_default().push(i as u32);
            }
        }
        Cells { width, points }
    }

    /// The points that may be within the cells' width of `p`: every one that is, and others of the
    /// 27 cells around it, for the caller to measure. None for a `p` that is not finite.
    pub fn near(&self, p: [f64; 3]) -> impl Iterator<Item = u32> + '_ {
        let around = p.iter().all(|v| v.is_finite()).then(|| {
            let [x, y, z] = key(p, self.width);
            (-1..=1).flat_map(move |dx| {
                (-1..=1).flat_map(move |dy| (-1..=1).map(move |dz| [x + dx, y + dy, z + dz]))
            })
        });
        around
            .into_iter()
            .flatten()
            .filter_map(|cell| self.points.get(&cell))
            .flatten()
            .copied()
    }
}

fn key(p: [f64; 3], width: f64) -> [i64; 3] {
    p.map(|v| (v / width).floor() as i64)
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
