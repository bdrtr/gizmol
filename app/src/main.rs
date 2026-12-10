//! # gizmol
//!
//! A molecular viewer for researchers, on the Gizmo engine.
//!
//! ```text
//! gizmol FILE.xyz    view a structure or a trajectory; the file is watched and read again
//!                    when it changes, so a running simulation can be followed
//! gizmol             benzene, built in
//! gizmol --test      the viewer driven without a window: its own checks
//! ```

mod controls;
mod draw;
mod hud;
mod marks;
mod orbit;
mod selftest;
mod view;

use std::path::PathBuf;

use gizmo::prelude::*;
use gizmo::simple::{SimpleAppExt, SimpleSceneState};

const USAGE: &str = "usage: gizmol [FILE.xyz] | --test";

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.iter().any(|a| a == "--test") {
        gizmo::simple::run_self_test(selftest::run);
    }
    if args.iter().any(|a| a == "--help" || a == "-h") || args.len() > 1 {
        println!("{USAGE}");
        return;
    }
    let source = match args.first() {
        Some(path) => {
            let path = PathBuf::from(path);
            // Refused here, with the line, rather than in a window with nothing in it.
            if let Err(e) = gizmol_core::read(&path) {
                eprintln!("gizmol: {e}");
                std::process::exit(1);
            }
            view::Source::File(path)
        }
        None => view::Source::Sample("benzene (built in)", gizmol_core::samples::benzene()),
    };
    App::<SimpleSceneState>::new("gizmol", 1280, 800)
        .with_simple_scene(move |scene, _state| {
            let font = load_font(scene.renderer);
            if let Err(e) = view::setup(scene.world, font, source.clone()) {
                tracing::error!("{e}");
            }
        })
        .replace_update(view::update)
        .run()
        .expect("the window could not be opened");
}

fn load_font(renderer: &mut gizmo::renderer::Renderer) -> gizmo::renderer::text::FontId {
    renderer.load_system_font().unwrap_or_else(|_| {
        renderer
            .load_font(gizmo::renderer::text::synthetic::synthetic_face())
            .expect("the synthetic face always parses")
    })
}
