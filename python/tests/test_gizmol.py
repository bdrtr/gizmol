"""The package against gizmol itself, which GIZMOL names: `python -m unittest discover python/tests`."""

import os
import sys
import sysconfig
import tempfile
import unittest
from pathlib import Path
from unittest import mock

HERE = Path(__file__).resolve()
try:
    import gizmol
except ImportError:
    # Not installed: as it is here.
    sys.path.insert(0, str(HERE.parents[1] / "src"))
    import gizmol

DATA = HERE.parents[2] / "core" / "tests" / "data"
CRAMBIN = DATA / "1crn.pdb"

# Two waters that move by 0.1 Å a frame.
RUN = "".join(
    f"4\nframe {k}\nO 0 0 0\nH 0.96 0 0\nO {3 + k / 10} 0 0\nH {3.96 + k / 10} 0 0\n" for k in range(5)
)


def drawn(test, draw):
    """What `draw` gives; where no graphics driver is, as on some of CI's systems, the test is skipped."""
    try:
        return draw()
    except gizmol.Error as why:
        if "driver" in str(why) or "adapter" in str(why):
            test.skipTest(str(why))
        raise


class OfCrambin(unittest.TestCase):
    def setUp(self):
        self.view = gizmol.open(CRAMBIN)
        self.addCleanup(self.view.quit)
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = Path(folder.name).resolve()

    def test_commands_are_methods(self):
        view = self.view.style("licorice").colour("chain").outlines(True)
        self.assertIs(view, self.view)
        self.assertIn("part 1: all as licorice, chain", view.list())
        view.polar_contacts("5-9").draw("residues 10-20", "surface", "rainbow")
        self.assertIn("10-20 as surface, rainbow", view.list())
        self.assertIn("polar_contacts", dir(view))
        self.assertIn("SELECTION", view.help("draw"))
        self.assertFalse(hasattr(view, "stile"))

    def test_what_cannot_be_done_is_an_error_and_the_next_is_done(self):
        with self.assertRaisesRegex(gizmol.Error, "is it style"):
            self.view.run("stile cartoon")
        with self.assertRaisesRegex(gizmol.Error, "nowhere.pdb"):
            self.view.open("nowhere.pdb")
        with self.assertRaises(ValueError):
            self.view.style("cartoon\nstyle surface")
        with self.assertRaises(TypeError):
            self.view.around(None)
        self.assertIn("327 atoms", self.view.list())

    def test_what_is_measured_is_a_number(self):
        self.assertEqual(self.view.measure("#1", "#2"), 1.5)
        self.assertEqual(self.view.measure("#1", "#2", "#3"), 108.2)
        self.assertEqual(self.view.measure("#1", "#2", "#3", "#5"), -116.8)

    def test_the_area_water_can_touch_is_a_number_and_a_table(self):
        whole = self.view.area()
        self.assertTrue(2900 < whole < 3100, whole)
        first, rest = (self.view.area(some, beside="all") for some in ("1-9", "10-46"))
        self.assertAlmostEqual(first + rest, whole, delta=0.2)
        self.assertGreater(self.view.area("1-9"), first)
        areas = self.view.areas("1-9", "all")
        self.assertEqual((len(areas), areas[1]["residue"], areas[1]["number"]), (9, "THR", 2))
        self.assertAlmostEqual(sum(areas["area (Å²)"]), first, delta=0.1)
        self.assertEqual(len(self.view.follow_area("1-9")), 1)

    def test_atoms_are_a_table(self):
        atoms = self.view.atoms("chain A and 1")
        self.assertEqual(len(atoms), 7)
        self.assertEqual((atoms[0]["atom"], atoms[0]["number"], atoms[0]["x"]), ("N", 1, 17.047))
        self.assertEqual(atoms["element"], ["N", "C", "C", "O", "C", "O", "C"])
        self.assertEqual([row["index"] for row in atoms], list(range(1, 8)))
        self.assertEqual(len(atoms[2:4]), 2)
        self.assertIsNone(atoms[0]["charge"])
        self.assertIn("<td>THR</td>", atoms._repr_html_())
        with self.assertRaisesRegex(KeyError, "occupancy"):
            atoms["mass"]
        atoms.save(self.folder / "atoms.csv")
        self.assertEqual(len((self.folder / "atoms.csv").read_text("utf-8").splitlines()), 8)

    def test_atoms_are_written_for_other_programs(self):
        written = self.folder / "the first.pdb"
        self.assertIs(self.view.write("1-2", written), self.view)
        lines = written.read_text().splitlines()
        atoms = [line for line in lines if line.startswith(("ATOM", "HETATM"))]
        self.assertEqual(len(atoms), len(self.view.atoms("1-2")))

    def test_what_is_shown_is_saved_and_opened_again(self):
        self.view.style("licorice").hide("5-9").keep("the front")
        script, session = self.folder / "a figure.gzs", self.folder / "a figure.gizmol"
        shown = self.view.save(script).save(session).list()
        self.assertEqual(self.view.run("clear"), None)
        self.assertEqual(self.view.script(script).list(), shown)
        with gizmol.open(session) as again:
            self.assertEqual(again.list(), shown)

    def test_a_picture_is_drawn_and_shows_itself(self):
        path = self.folder / "a picture.png"
        picture = drawn(self, lambda: self.view.picture(path, (320, 200)))
        self.assertEqual(picture.data, path.read_bytes())
        self.assertEqual(repr(picture), "<gizmol.Picture 320x200>")
        self.assertEqual(self.view.picture(size="320x200").data, picture.data)
        data, shown = self.view._repr_png_()
        self.assertEqual(data[:4], b"\x89PNG")
        self.assertEqual((shown["width"], shown["height"]), gizmol.SHOWN)

    def test_names_are_seen_from_the_folder_python_is_in(self):
        before = os.getcwd()
        self.addCleanup(os.chdir, before)
        (self.folder / "mine.pdb").write_bytes(CRAMBIN.read_bytes())
        os.chdir(self.folder)
        self.assertIn("mine.pdb", self.view.open("mine.pdb").list())


class OfARun(unittest.TestCase):
    def test_a_run_is_followed(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "waters.xyz"
            path.write_text(RUN)
            with gizmol.open(path) as view:
                self.assertEqual(view.frame(5).measure("#1", "#3"), 3.4)
                apart = view.follow("#1", "#3")
                self.assertEqual(apart["frame"], [1, 2, 3, 4, 5])
                self.assertEqual(apart[apart.columns[-1]], [3.0, 3.1, 3.2, 3.3, 3.4])


class OfTheProcess(unittest.TestCase):
    def test_it_ends_with_the_view(self):
        with gizmol.View() as view:
            process = view._process
            self.assertRegex(view.version, r"^\d+\.\d+\.\d+$")
        self.assertIsNotNone(process.poll())
        self.assertEqual(repr(view), "<gizmol.View, ended>")
        with self.assertRaisesRegex(gizmol.Error, "has ended"):
            view.run("list")

    def test_one_that_dies_is_said_to_have(self):
        view = gizmol.View()
        view._process.kill()
        view._process.wait()
        with self.assertRaisesRegex(gizmol.Error, "ended"):
            view.run("list")

    def test_one_that_is_not_there_is_said_not_to_be(self):
        with self.assertRaisesRegex(gizmol.Error, "does not start"):
            gizmol.View(program=str(HERE.parent / "no gizmol"))
        # (an older one, which knows no --pipe, says so and ends)
        with self.assertRaisesRegex(gizmol.Error, "ended"):
            gizmol.View(program=sys.executable)


class TheProgram(unittest.TestCase):
    def test_the_one_pip_put_with_the_module_is_driven_unless_another_is_named(self):
        with tempfile.TemporaryDirectory() as folder:
            installed = Path(folder) / ("gizmol" + (sysconfig.get_config_var("EXE") or ""))
            installed.write_bytes(b"")
            # (where this Python's scripts are, which need not be on the PATH)
            scripts = mock.patch.object(sysconfig, "get_path", return_value=folder)
            with scripts, mock.patch.dict(os.environ, {"GIZMOL": ""}):
                self.assertEqual(gizmol.program(), str(installed))
            named = str(HERE)
            with scripts, mock.patch.dict(os.environ, {"GIZMOL": named}):
                self.assertEqual(gizmol.program(), named)


if __name__ == "__main__":
    unittest.main()
