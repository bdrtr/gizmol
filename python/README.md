# gizmol from Python

Molecules opened, drawn and measured with [gizmol](https://github.com/bdrtr/gizmol), from a script or a
notebook, without a window.

```bash
pip install gizmol
```

The package needs nothing but Python 3.10, and has the program in it: for Linux (x86-64 or ARM, with glibc 2.34 or
later: Ubuntu 22.04, Debian 12, Fedora 35, RHEL 9 and those since), Windows (x86-64 or ARM) and macOS 11 or later. The module drives
that one, or another named in the environment variable `GIZMOL`, which has to be
[0.2.0](https://github.com/bdrtr/gizmol/releases) or later: 0.1.0 cannot be driven by another program. Elsewhere,
`pip install ./python` in a copy of [the repository](https://github.com/bdrtr/gizmol) builds the program, with Rust.

```python
import gizmol

view = gizmol.open("4hhb")
view.style("cartoon").colour("chain").light("soft").background("white")
view.draw("ligand", "licorice")
view.picture("haem.png", "85x60mm")
view                                             # in a notebook, what it shows
```

## What there is

**Every command is a method**, with `_` for `-` and the same after it as in a script: `view.turn("30 10")`,
`view.label("5-9")`, `view.depth_cue("on")` or `view.depth_cue(True)`. `view.help()` lists them, `view.help("draw")`
says what one takes, and [the guide](https://github.com/bdrtr/gizmol/blob/main/docs/GUIDE.md#scripts) says
what they do. `view.run("...")` does lines of a script as they are. What cannot be done raises `gizmol.Error` with
the reason, and the view stays as it was.

**What is asked for comes as Python has it:**

```python
view.measure("chain A and 87 and atom NE2", "chain A and ligand and atom FE")      # 2.14, in Å

run = gizmol.open("md.gro", "md.xtc")
apart = run.follow("25 and atom CG", "ligand and atom O2")       # in every frame of the run
apart["frame"], apart["distance (Å)"]                            # its columns, as lists
pandas.DataFrame(run.rmsf("protein"))                            # a table is rows, each a dict
```

`follow`, `follow_contacts`, `rmsd`, `rmsf`, `areas`, `follow_area` and `atoms` give such tables, which `save("apart.csv")`
writes. `area("chain A", beside="chain B")` is a number: what water can touch of the one by the other, in Å².
`view.write("chain A", "a.pdb")` writes the atoms where they are shown, into a `.pdb` or a `.cif`.

**Pictures and films** go into a file, or with no name are there to be shown: `view.picture()`,
`view.film(of="turn", seconds=8)`.

## A hundred figures

```python
import gizmol

with gizmol.View() as view:
    for entry in ["4hhb", "1hsg", "3ptb"]:                       # and so on
        view.defaults()                                          # nothing is left of the one before
        view.open(entry).run("""
            background white
            light soft
            draw ligand as licorice
        """)
        view.picture(f"{entry}.png", "85x60mm")
        view.save(f"{entry}.gzs")                                # the script that draws it again
```

The same commands draw the same picture, byte for byte, on the same computer. (What Windows itself draws with
where there is no graphics driver is the exception: there it is the same only to the eye.) Each entry is fetched
once and kept.
