//! A plot, as far as it needs no window: the round numbers along its axes, and which pixels of each
//! column a line through its values passes.
//!
//! A run has more frames than a plot has columns of pixels. Each column shows the lowest and the
//! highest the line is there ([`columns`]), so that a jump of one frame among a hundred thousand is
//! seen; and over that the mean of its frames ([`means`]), so that the course of the rest is.

/// The round numbers from `from` to `to`, 1, 2 or 5 times a power of ten apart: as many as there can
/// be with no more than `most`.
pub fn round_numbers(from: f64, to: f64, most: usize) -> Vec<f64> {
    let span = to - from;
    if !(span.is_finite() && span > 0.0 && most > 0) {
        return Vec::new();
    }
    let mut size = 10_f64.powf((span / most as f64).log10().floor());
    loop {
        for step in [size, 2.0 * size, 5.0 * size] {
            // (a hair over either end is rounding)
            let first = (from / step - 1e-9).ceil() as i64;
            let last = (to / step + 1e-9).floor() as i64;
            if last - first < most as i64 {
                return (first..=last).map(|k| k as f64 * step).collect();
            }
        }
        size *= 10.0;
    }
}

/// `numbers`, evenly apart, as an axis has them written: all to the digits their steps need.
pub fn written(numbers: &[f64]) -> Vec<String> {
    let step = match numbers {
        [first, second, ..] => second - first,
        [one] => one.abs(),
        [] => return Vec::new(),
    };
    let digits = match step > 0.0 {
        true => (-(step.log10() + 1e-9).floor()).max(0.0) as usize,
        false => 0,
    };
    let each = numbers.iter().map(|v| format!("{v:.digits$}"));
    each.collect()
}

/// The lowest and the highest of the line through `points` in each of `width` columns, which are one
/// apart along x; none where it does not pass. The points come in the order of their x; one whose y is
/// not a number breaks the line.
pub fn columns(
    points: impl IntoIterator<Item = (f64, f64)>,
    width: usize,
) -> Vec<Option<[f64; 2]>> {
    let mut columns: Vec<Option<[f64; 2]>> = vec![None; width];
    let mut pass = |column: usize, [low, high]: [f64; 2]| {
        if let Some(column) = columns.get_mut(column) {
            let [l, h] = column.unwrap_or([low, high]);
            *column = Some([l.min(low), h.max(high)]);
        }
    };
    let mut last: Option<(f64, f64)> = None;
    for (x, y) in points {
        if y.is_nan() {
            last = None;
            continue;
        }
        let (from, start) = last.unwrap_or((x, y));
        let at = |along: f64| match x > from {
            true => start + (y - start) * ((along - from) / (x - from)).clamp(0.0, 1.0),
            false => y,
        };
        for column in from.max(0.0) as usize..=x.max(0.0) as usize {
            let ends = [at(column as f64), at(column as f64 + 1.0)];
            // (in the column a point is in, the line ends at it or turns there)
            let low = ends[0].min(ends[1]);
            pass(column, [low, ends[0].max(ends[1])]);
        }
        pass(x.max(0.0) as usize, [y, y]);
        last = Some((x, y));
    }
    columns
}

/// The mean of `points` in each of `width` columns that has some, at the column's middle: points again,
/// of a line through them.
pub fn means(points: impl IntoIterator<Item = (f64, f64)>, width: usize) -> Vec<(f64, f64)> {
    let mut sums = vec![(0.0, 0_usize); width];
    for (x, y) in points.into_iter().filter(|(_, y)| !y.is_nan()) {
        if let Some((sum, count)) = sums.get_mut(x.max(0.0) as usize) {
            *sum += y;
            *count += 1;
        }
    }
    let each = sums.iter().enumerate().filter(|(_, (_, count))| *count > 0);
    let each = each.map(|(k, (sum, count))| (k as f64 + 0.5, sum / *count as f64));
    each.collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_axis_has_round_numbers_and_no_more_than_there_is_room_for() {
        assert_eq!(round_numbers(0.0, 6.8, 4), [0.0, 2.0, 4.0, 6.0]);
        assert_eq!(round_numbers(0.0, 1.0, 3), [0.0, 0.5, 1.0]);
        assert_eq!(round_numbers(3.0, 48.0, 5), [10.0, 20.0, 30.0, 40.0]);
        assert_eq!(
            round_numbers(0.0, 0.3, 4),
            [0.0, 0.1, 0.2, 0.30000000000000004]
        );
        for most in 1..12 {
            for (from, to) in [(0.0, 0.0173), (1.0, 60_550.0), (-3.0, 4.0), (9.0, 9.5)] {
                let numbers = round_numbers(from, to, most);
                assert!(numbers.len() <= most, "{from} to {to}: {numbers:?}");
                let within = |v: &f64| *v >= from - 1e-9 && *v <= to + 1e-9;
                assert!(numbers.iter().all(within));
                assert!(most < 3 || !numbers.is_empty());
            }
        }
        assert!(round_numbers(2.0, 2.0, 4).is_empty());
        assert!(round_numbers(0.0, f64::NAN, 4).is_empty());
    }

    #[test]
    fn an_axis_s_numbers_are_written_to_the_same_digits() {
        assert_eq!(written(&[0.0, 0.5, 1.0]), ["0.0", "0.5", "1.0"]);
        assert_eq!(written(&[0.0, 2.0, 4.0]), ["0", "2", "4"]);
        assert_eq!(written(&[0.0, 0.02, 0.04]), ["0.00", "0.02", "0.04"]);
        assert_eq!(written(&[0.0, 0.1, 0.1 + 0.2]), ["0.0", "0.1", "0.3"]);
        assert_eq!(written(&[1000.0, 2000.0]), ["1000", "2000"]);
        assert!(written(&[]).is_empty());
    }

    #[test]
    fn a_line_passes_every_column_between_its_points_and_no_jump_is_lost() {
        // Two points ten apart: a slope, each column its part of it.
        let slope = columns([(0.0, 0.0), (10.0, 10.0)], 11);
        assert_eq!(slope[0], Some([0.0, 1.0]));
        assert_eq!(slope[7], Some([7.0, 8.0]));
        assert_eq!(slope[10], Some([10.0, 10.0]));
        // A thousand frames a column, one of them far out.
        let points = (0..10_000).map(|k| (k as f64 / 1000.0, if k == 4321 { 9.0 } else { 1.0 }));
        let many = columns(points, 10);
        for (k, column) in many.iter().enumerate() {
            assert_eq!(*column, Some([1.0, if k == 4 { 9.0 } else { 1.0 }]));
        }
        // Broken between two chains.
        let broken = [(0.5, 1.0), (1.5, 1.0), (2.0, f64::NAN), (6.5, 3.0)];
        let broken = columns(broken, 8);
        let passes: Vec<bool> = broken.iter().map(Option::is_some).collect();
        let expected = [true, true, false, false, false, false, true, false];
        assert_eq!(passes, expected);
        assert!(columns([], 3).iter().all(Option::is_none));
        let points = (0..40).map(|k| (f64::from(k) / 10.0, f64::from(k % 10)));
        let broken = points.filter(|(x, _)| !(1.0..2.0).contains(x));
        let expected = [(0.5, 4.5), (2.5, 4.5), (3.5, 4.5)];
        assert_eq!(
            means(broken.chain([(3.95, f64::NAN), (4.0, 1.0)]), 4),
            expected
        );
        // One past the last column is in none.
        assert_eq!(columns([(3.0, 1.0)], 3), [None; 3]);
    }
}
