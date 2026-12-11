//! Very many copies of one shape, a ball or a stick, as the engine's instance sets, each copy drawn as the
//! round shape it stands for ([`Impostor`]): a quad, each of whose pixels is the shape where that pixel's ray
//! meets it — round however near it is, and four corners however many copies there are. One set for all of
//! them, or, where there are hundreds of thousands, one for each [part](PART) of the space they fill, so that
//! the engine leaves out what is out of view.

use gizmo::prelude::*;

/// What there are copies of: the engine's ball of radius 1, or its cylinder of radius 1 from −1 to 1 on Y.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Form {
    Ball,
    Stick,
}

/// Up to this many copies are one set.
const WHOLE: usize = 200_000;
/// How many copies a part has.
const PART: usize = 8192;

impl Form {
    /// What the engine draws each copy as.
    fn impostor(self) -> Impostor {
        match self {
            Form::Ball => Impostor::Sphere,
            Form::Stick => Impostor::Cylinder,
        }
    }

    /// The engine's mesh of the shape: what it stands for, and what is drawn where no impostor is — a
    /// shadow, a path with no G-buffer — which none of gizmol's views has.
    fn mesh(self) -> MeshSource {
        let named = match self {
            Form::Ball => "sphere",
            Form::Stick => "cylinder",
        };
        MeshSource(named.into())
    }
}

/// The copies of one form.
pub struct Copies {
    form: Form,
    material: MaterialDesc,
    /// The sets: one of all the copies, or one a part.
    parts: Vec<Entity>,
    /// Which copy comes when, where there are parts: those near one another together.
    order: Vec<u32>,
}

impl Copies {
    /// None yet, `material` what they will be made of.
    pub fn new(world: &mut World, form: Form, material: MaterialDesc) -> Copies {
        Copies {
            form,
            parts: vec![part(world, form, &material)],
            material,
            order: Vec::new(),
        }
    }

    /// The set of all of them, or of the first part.
    pub fn first(&self) -> Entity {
        self.parts[0]
    }

    /// Has them made of `material`.
    pub fn set_material(&mut self, world: &mut World, material: MaterialDesc) {
        for &part in &self.parts {
            world.add_component(part, material.clone());
        }
        self.material = material;
    }

    /// Draws `copies` and no others.
    pub fn show(&mut self, world: &mut World, copies: Vec<CompactInstance>) {
        let impostor = self.form.impostor();
        let drawn =
            |copies: Vec<CompactInstance>| MeshInstances::compact(copies).with_impostor(impostor);
        let count = match copies.len() {
            0..=WHOLE => 1,
            many => many.div_ceil(PART),
        };
        for part in self.parts.drain(count.min(self.parts.len())..) {
            world.despawn(part);
        }
        if count == 1 {
            self.order = Vec::new();
            world.add_component(self.parts[0], drawn(copies));
            return;
        }
        // (what moves stays about where it was, and the order as good as it was)
        if self.order.len() != copies.len() {
            self.order = along_a_curve(&copies);
        }
        while self.parts.len() < count {
            self.parts.push(part(world, self.form, &self.material));
        }
        for (&part, which) in self.parts.iter().zip(self.order.chunks(PART)) {
            let its: Vec<_> = which.iter().map(|&k| copies[k as usize]).collect();
            world.add_component(part, drawn(its));
        }
    }
}

/// A set of `form`, of `material`, with no copies yet.
fn part(world: &mut World, form: Form, material: &MaterialDesc) -> Entity {
    world.spawn_bundle((
        Transform::new(Vec3::ZERO),
        GlobalTransform::default(),
        // White: each copy's colour multiplies it.
        material.clone(),
        MeshRenderer::new(),
        MeshInstances::default(),
        form.mesh(),
    ))
}

/// The copies in an order that has those near one another about together: along a curve through all of the
/// space they are in (Morton's).
fn along_a_curve(copies: &[CompactInstance]) -> Vec<u32> {
    const CELLS: f32 = 1023.0;
    let places = copies.iter().map(CompactInstance::translation);
    let (low, high) = places.clone().fold(
        (Vec3::splat(f32::MAX), Vec3::splat(f32::MIN)),
        |(low, high), at| (low.min(at), high.max(at)),
    );
    let cell = ((high - low).max_element() / CELLS).max(f32::MIN_POSITIVE);
    let spread = |v: f32| {
        // Two zeros before each of the ten digits.
        let v = v as u32;
        let v = (v | v << 16) & 0x0300_00FF;
        let v = (v | v << 8) & 0x0300_F00F;
        let v = (v | v << 4) & 0x030C_30C3;
        (v | v << 2) & 0x0924_9249
    };
    let along = |at: Vec3| {
        let [x, y, z] = ((at - low) / cell).to_array().map(spread);
        x | y << 1 | z << 2
    };
    let mut order: Vec<(u32, u32)> = places.map(along).zip(0..).collect();
    order.sort_unstable();
    order.into_iter().map(|(_, k)| k).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A block of `n`³ balls of radius 1, 3 apart, about the origin.
    fn block(n: i32) -> Vec<CompactInstance> {
        let at = |k: i32| (k as f32 - (n - 1) as f32 / 2.0) * 3.0;
        let places = (0..n * n * n).map(|k| Vec3::new(at(k / n / n), at(k / n % n), at(k % n)));
        let copies = places.map(|at| CompactInstance::new(Vec3::ONE, Quat::IDENTITY, at));
        copies.collect()
    }

    /// The sets of `copies`, as they are in `world`.
    fn sets(world: &World, copies: &Copies) -> Vec<MeshInstances> {
        let sets = world.query::<&MeshInstances>();
        let set = |part: &Entity| sets.get(*part).expect("a set").clone();
        copies.parts.iter().map(set).collect()
    }

    #[test]
    fn a_few_are_one_set_and_very_many_one_a_part_of_the_space_they_fill() {
        let mut world = World::new();
        let mut copies = Copies::new(&mut world, Form::Ball, MaterialDesc::new());
        let first = copies.first();
        copies.show(&mut world, block(20));
        let one = sets(&world, &copies);
        assert_eq!((one.len(), one[0].len()), (1, 8000));
        assert_eq!(one[0].impostor(), Some(Impostor::Sphere));

        // 216 000 of them, 180 across: every one in a part, as balls, and near those that are.
        copies.show(&mut world, block(60));
        let parts = sets(&world, &copies);
        let count: usize = parts.iter().map(MeshInstances::len).sum();
        assert_eq!((parts.len(), count), (27, 216_000));
        assert!(parts
            .iter()
            .all(|part| part.impostor() == Some(Impostor::Sphere)));
        let across = |part: &MeshInstances| {
            let places = part.compact_instances().expect("compact").iter();
            let (low, high) = places.map(CompactInstance::translation).fold(
                (Vec3::splat(f32::MAX), Vec3::splat(f32::MIN)),
                |(low, high), at| (low.min(at), high.max(at)),
            );
            low.distance(high)
        };
        let across = parts.iter().map(across).sum::<f32>() / 27.0;
        assert!(across < 180.0, "{across}");
        let mut order = copies.order.clone();
        order.sort_unstable();
        assert!(order.into_iter().eq(0..216_000));

        // Few again: the one set there was, and no other left in the world.
        copies.show(&mut world, block(3));
        assert_eq!((copies.parts.len(), copies.first()), (1, first));
        assert_eq!(world.query::<&MeshInstances>().iter().count(), 1);
    }
}
