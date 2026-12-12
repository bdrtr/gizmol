//! How much of the light from all around reaches each place of a drawing, as on an overcast day: what
//! stands out has nearly all of it, and the bottom of a pocket or the inside of a protein little. It
//! shows depth where a lamp beside the eye lights near and far alike, and casts no shadow to take for
//! something.
//!
//! The sky is a few dozen directions spread evenly, each with the one across from it. Along each such
//! axis the drawing is looked at once, and how far it reaches either way is noted in every square of a
//! grid ([`Sky::over`]); a place is open to a direction if nothing in its square reaches farther that way
//! than it does. So the light does not change as the molecule is turned, and ten thousand atoms take a
//! hundredth of a second.

use std::ops::Range;

use crate::mesh::TriMesh;
use crate::parallel::in_parallel;
use crate::style::Ball;

/// How many axes the light comes along, from both ends of each: enough for its shades to run into one
/// another.
const AXES: usize = 32;

/// Balls and triangles past which there are fewer, and how many: each is less of what is seen, and has
/// to be looked at along all of them.
const MANY: usize = 50_000;
const FEWER: usize = 16;

/// The finest a grid's squares are, Å, and the most of them along a side.
const FINEST: f32 = 0.6;
const MOST: usize = 512;

/// Over how much, Å, a place goes from open to a direction to shut off from it.
const SOFT: f32 = 1.5;

/// The light from all around, and what a drawing has in the way of it.
#[doc(alias("ambient occlusion", "ao"))]
pub struct Sky {
    looks: Vec<Look>,
}

impl Sky {
    /// The light over `balls` and `mesh`.
    pub fn over(balls: &[Ball], mesh: &TriMesh) -> Sky {
        let count = match balls.len() + mesh.triangles.len() > MANY {
            true => FEWER,
            false => AXES,
        };
        let looks = in_parallel(count, |k| Look::along(axis(k, count), balls, mesh));
        Sky { looks }
    }

    /// How much of it reaches each of `balls`, 0 to 1, the mean of all its sides: of one among others
    /// about half at the most.
    pub fn of_balls(&self, balls: &[Ball]) -> Vec<f32> {
        in_parallel(balls.len(), |k| self.open_round(&balls[k]))
    }

    /// How much of it reaches each of `mesh`'s vertices, 0 to 1.
    pub fn of_mesh(&self, mesh: &TriMesh) -> Vec<f32> {
        in_parallel(mesh.positions.len(), |v| {
            self.open_at(mesh.positions[v], mesh.normals[v])
        })
    }

    /// How much of it reaches `at` on a surface that faces `normal`, 0 to 1.
    fn open_at(&self, at: [f32; 3], normal: [f32; 3]) -> f32 {
        let (mut had, mut all) = (0.0, 0.0);
        for look in &self.looks {
            // From one end of each axis or the other.
            let facing = dot(look.axis, normal);
            had += facing.abs() * look.open(at, usize::from(facing < 0.0));
            all += facing.abs();
        }
        if all > 0.0 {
            had / all
        } else {
            1.0
        }
    }

    /// The same of a ball: the mean of all its sides.
    fn open_round(&self, ball: &Ball) -> f32 {
        let ends = |look: &Look| {
            let end = |by: f32| [0, 1, 2].map(|k| ball.centre[k] + look.axis[k] * by);
            look.open(end(ball.radius), 0) + look.open(end(-ball.radius), 1)
        };
        self.looks.iter().map(ends).sum::<f32>() / (2 * self.looks.len()) as f32
    }
}

/// The drawing seen along an axis.
struct Look {
    /// The axis, and the two across it.
    axis: [f32; 3],
    across: [[f32; 3]; 2],
    /// The corner of the grid, along the two.
    from: [f32; 2],
    /// A square's side, Å, and how many there are along the two.
    square: f32,
    size: [usize; 2],
    /// How far the drawing reaches in each along the axis, and how far the other way.
    reach: [Vec<f32>; 2],
}

impl Look {
    fn along(axis: [f32; 3], balls: &[Ball], mesh: &TriMesh) -> Look {
        let helper = match axis[0].abs() < 0.7 {
            true => [1.0, 0.0, 0.0],
            false => [0.0, 1.0, 0.0],
        };
        let u = unit(cross(axis, helper));
        let across = [u, cross(axis, u)];
        let (mut from, mut to) = ([f32::MAX; 2], [f32::MIN; 2]);
        let mut take_in = |at: [f32; 3], radius: f32| {
            for k in 0..2 {
                let at = dot(across[k], at);
                from[k] = from[k].min(at - radius);
                to[k] = to[k].max(at + radius);
            }
        };
        balls.iter().for_each(|b| take_in(b.centre, b.radius));
        mesh.positions.iter().for_each(|&at| take_in(at, 0.0));
        let widest = (to[0] - from[0]).max(to[1] - from[1]).max(0.0);
        let square = FINEST.max(widest / MOST as f32);
        let size = match from[0] <= to[0] {
            true => [0, 1].map(|k| ((to[k] - from[k]) / square) as usize + 1),
            false => [0, 0],
        };
        let mut look = Look {
            axis,
            across,
            from,
            square,
            size,
            reach: [0, 1].map(|_| vec![f32::MIN; size[0] * size[1]]),
        };
        balls.iter().for_each(|ball| look.take_ball(ball));
        let placed = |&at: &[f32; 3]| {
            let [x, y] = look.place(at);
            [x, y, dot(axis, at)]
        };
        let corners: Vec<[f32; 3]> = mesh.positions.iter().map(placed).collect();
        for triangle in &mesh.triangles {
            look.take_triangle(triangle.map(|v| corners[v as usize]));
        }
        look
    }

    /// Where `at` is on the grid, in squares from its corner.
    fn place(&self, at: [f32; 3]) -> [f32; 2] {
        [0, 1].map(|k| (dot(self.across[k], at) - self.from[k]) / self.square)
    }

    /// The columns (`k` 0) or rows (1) whose middles are between `low` and `high`, places on the grid.
    fn between(&self, k: usize, low: f32, high: f32) -> Range<usize> {
        // (a cast rounds down, and has what is below the first as the first)
        let end = ((high + 0.5) as usize).min(self.size[k]);
        ((low + 0.5) as usize).min(end)..end
    }

    fn take_ball(&mut self, ball: &Ball) {
        let height = dot(self.axis, ball.centre);
        let radius = ball.radius / self.square;
        let [x, y] = self.place(ball.centre);
        for row in self.between(1, y - radius, y + radius) {
            let up = row as f32 + 0.5 - y;
            let left = radius * radius - up * up;
            let wide = left.max(0.0).sqrt();
            let columns = self.between(0, x - wide, x + wide);
            let first = columns.start as f32 + 0.5 - x;
            let start = row * self.size[0];
            let squares = start + columns.start..start + columns.end;
            let [there, back] = &mut self.reach;
            let reach = there[squares.clone()].iter_mut().zip(&mut back[squares]);
            for (k, (there, back)) in reach.enumerate() {
                let aside = first + k as f32;
                let half = (left - aside * aside).max(0.0).sqrt() * self.square;
                *there = there.max(half + height);
                *back = back.max(half - height);
            }
        }
    }

    /// Takes in the triangle of `corners`, each given as its place on the grid and how far along the axis
    /// it is, Å.
    fn take_triangle(&mut self, corners: [[f32; 3]; 3]) {
        let [a, b, c] = corners;
        let middles = |k: usize| {
            let (low, high) = (a[k].min(b[k]).min(c[k]), a[k].max(b[k]).max(c[k]));
            self.between(k, low, high)
        };
        let (columns, rows) = (middles(0), middles(1));
        // (most of a fine mesh's lie between the squares' middles)
        if columns.is_empty() || rows.is_empty() {
            return;
        }
        let turned = |a: [f32; 3], b: [f32; 3], x: f32, y: f32| {
            (b[0] - a[0]) * (y - a[1]) - (b[1] - a[1]) * (x - a[0])
        };
        let area = turned(a, b, c[0], c[1]);
        if area == 0.0 {
            return;
        }
        for row in rows {
            for column in columns.clone() {
                let (x, y) = (column as f32 + 0.5, row as f32 + 0.5);
                // How much of each corner is there.
                let parts = [
                    turned(b, c, x, y) / area,
                    turned(c, a, x, y) / area,
                    turned(a, b, x, y) / area,
                ];
                if parts.iter().all(|part| *part >= 0.0) {
                    let height = parts[0] * a[2] + parts[1] * b[2] + parts[2] * c[2];
                    let square = row * self.size[0] + column;
                    let [there, back] = &mut self.reach;
                    there[square] = there[square].max(height);
                    back[square] = back[square].max(-height);
                }
            }
        }
    }

    /// How open the place `at` is to the light from an end of the axis — 0, the one it points to, or 1 —
    /// from 0 to 1.
    fn open(&self, at: [f32; 3], end: usize) -> f32 {
        let place = self.place(at);
        if (0..2).any(|k| place[k] < 0.0 || place[k] >= self.size[k] as f32) {
            return 1.0;
        }
        let reach = self.reach[end][place[1] as usize * self.size[0] + place[0] as usize];
        let height = dot(self.axis, at) * [1.0, -1.0][end];
        // (what it stands on is as high as it, but for the slope from there to the square's middle)
        let over = reach - height - self.square;
        1.0 - (over / SOFT).clamp(0.0, 1.0)
    }
}

/// The `k`th of `count` axes spread evenly: along a spiral from the pole to the equator, a golden angle
/// on at every step.
fn axis(k: usize, count: usize) -> [f32; 3] {
    let z = 1.0 - (2 * k + 1) as f32 / (2 * count) as f32;
    let round = k as f32 * std::f32::consts::PI * (3.0 - 5.0_f32.sqrt());
    let wide = (1.0 - z * z).sqrt();
    [wide * round.cos(), wide * round.sin(), z]
}

fn dot(a: [f32; 3], b: [f32; 3]) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(a: [f32; 3]) -> [f32; 3] {
    let length = dot(a, a).sqrt();
    a.map(|v| v / length)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ball(centre: [f32; 3], radius: f32) -> Ball {
        Ball {
            atom: 0,
            centre,
            radius,
        }
    }

    fn of_balls(balls: &[Ball]) -> Sky {
        Sky::over(balls, &TriMesh::default())
    }

    /// Balls 1 Å apart over a square 60 Å wide, at `height`.
    fn floor(height: f32) -> Vec<Ball> {
        let along = || (-30..=30).map(|i| i as f32);
        let row = |y: f32| along().map(move |x| ball([x, y, height], 1.0));
        along().flat_map(row).collect()
    }

    #[test]
    fn the_axes_are_spread_evenly() {
        for count in [FEWER, AXES] {
            let all: Vec<_> = (0..count).map(|k| axis(k, count)).collect();
            assert!(all.iter().all(|d| (dot(*d, *d) - 1.0).abs() < 1e-5));
            // Of light from all around a third comes along each axis, squared, and none across two.
            for i in 0..3 {
                for j in i..3 {
                    let part = all.iter().map(|d| d[i] * d[j]).sum::<f32>() / count as f32;
                    let want = if i == j { 1.0 / 3.0 } else { 0.0 };
                    assert!((part - want).abs() < 0.025, "{count}: {i}{j} {part}");
                }
            }
        }
    }

    #[test]
    fn what_stands_alone_is_open_and_what_is_walled_in_is_not() {
        let alone = [ball([0.0; 3], 1.7)];
        assert_eq!(of_balls(&alone).of_balls(&alone), [1.0]);
        assert_eq!(of_balls(&[]).of_balls(&alone), [1.0]);
        // One of a floor of them: light from above alone, half of it and what its softness lets in.
        let floor = floor(0.0);
        let open = of_balls(&floor).open_round(&ball([0.0; 3], 1.0));
        assert!((0.5..0.65).contains(&open), "{open}");
        // Its upper side has all of it, its under side all as well, and within it there is none.
        let sky = of_balls(&floor);
        let up = sky.open_at([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]);
        let down = sky.open_at([0.0, 0.0, -1.0], [0.0, 0.0, -1.0]);
        assert!(up > 0.97 && down > 0.97, "{up} {down}");
        let within = sky.open_at([0.0, 0.0, -1.5], [0.0, 0.0, 1.0]);
        assert!(within < 0.1, "{within}");
    }

    /// Between two floors light comes in from the sides alone, the less the nearer they are; a place
    /// on the upper one's top has all of it.
    #[test]
    fn a_cleft_is_darker_the_narrower_it_is() {
        // What a square 62 Å wide leaves of the light, seen from `away` under its middle: one less its
        // view factor, which is four times its quarter's.
        let left = |away: f32| {
            let long = (1.0 + (31.0 / away).powi(2)).sqrt();
            let x = 31.0 / away / long;
            1.0 - 4.0 * x * x.atan2(1.0) / std::f32::consts::PI
        };
        let up = [0.0, 0.0, 1.0];
        for away in [4.0_f32, 28.0, 88.0] {
            let mut balls = floor(0.0);
            balls.extend(floor(away + 2.0));
            let sky = of_balls(&balls);
            let top = sky.open_at([0.0, 0.0, away + 3.0], up);
            assert!(top > 0.97, "{top}");
            let open = sky.open_at([0.0, 0.0, 1.0], up);
            assert!(
                (open - left(away)).abs() < 0.05,
                "{open}, not {}",
                left(away)
            );
            // The same under two triangles for a ceiling, as under the balls' lower side.
            let at = |x: f32, y: f32| [x, y, away + 1.0];
            let ceiling = TriMesh {
                positions: vec![
                    at(-31.0, -31.0),
                    at(31.0, -31.0),
                    at(31.0, 31.0),
                    at(-31.0, 31.0),
                ],
                normals: vec![[0.0, 0.0, -1.0]; 4],
                owner: vec![0; 4],
                triangles: vec![[0, 1, 2], [0, 2, 3]],
            };
            let sky = Sky::over(&[], &ceiling);
            let under = sky.open_at([0.0, 0.0, 1.0], up);
            assert!(
                (under - left(away)).abs() < 0.05,
                "{under}, not {}",
                left(away)
            );
            let above = TriMesh {
                normals: vec![up; 4],
                ..ceiling
            };
            assert!(sky.of_mesh(&above).iter().all(|open| *open > 0.97));
        }
    }
}
