# Polycubes with pairwise distinct face areas

**Yusuke Saito** · December 26, 2026 · Unrefereed preprint

[Paper (PDF)](paper/main.pdf) · [日本語解説](README.ja.md) · [56 reduced grids](data/templates.jsonl) · [Coordinates](data/solutions.jsonl)

How many unit cubes does it take to make a solid in which no two faces have the same area?

**The minimum is 18 cubes.** The unique smallest solid has ten faces of areas 1, 2, 4, 5, 6, 7, 8, 10, 11 and 12. For nine faces there is a gap. You can build such a solid with 22 or 23 cubes, but you cannot use 24 or 25.

![Three minimum examples, with the bottom layer in blue and higher cubes in orange.](assets/gallery.png)

| Faces and sample model | All possible volumes | Shapes at the minimum |
| --- | --- | ---: |
| [9 faces](assets/faces-9.stl) | 22, 23 and every integer from 26 | 1 |
| [10 faces](assets/faces-10.stl) | Every integer from 18 | 1 |
| [11 faces](assets/faces-11.stl) | Every integer from 19 | 3 |

Every face count from nine onward occurs. The paper determines the full set of volumes for the first three counts. We identify translations, rotations and reflections. Counting mirror images separately doubles every number in the last column.

A polycube consists of unit lattice cubes connected through shared squares. A face is a maximal edge-connected patch of exposed squares in a common plane with the same outward normal. We count every boundary component, including cavity walls.

## Build the 18-cube solid

![Column heights for the three solids. Empty cells are gray.](assets/plans.png)

Use the middle plan. Start with a 5 by 2 rectangle, extend one corner by two cubes in a straight line, and place six more cubes on the end. The three pairs of opposite directions give area lists (2, 8, 10), (4, 5, 6, 7) and (1, 11, 12). The models above use 10 mm per cube edge.

## Why is the search finite?

The total area facing each way along an axis must be the same. Two faces alone along an axis would therefore have equal area. This forces at least nine faces. For 12 or more faces, at least 78 unit squares are exposed, while any connected solid of 18 cubes has at most 74.

For at most eleven faces, merge consecutive identical slices on each axis. Each retained cutting plane contains a face. Only four bounding boxes remain. The search reduces 332,032 binary arrays to 56 possible shapes before assigning positive integer widths to their strips. Faces correspond under stretching, and their areas are quadratic polynomials in the widths.

A second search uses the fact that one axis has exactly three faces. Oriented with its single face down, the solid is a union of columns of two heights. This gives 59 planar diagrams, which yield the same 56 reduced shapes and the same six small-volume representatives. Infinite families cover the unbounded ranges in the table.

## The consecutive case and prior work

[George Sicherman's June 2014 question](https://erich-friedman.github.io/mathmagic/0614.html) asks about prescribed areas with equal multiplicity. The table credits Alexey Nigin with the example of volume 19 having one face of each area from 1 to 11. [Luca Müller, Section 3](https://isitsolved.com/journal/2612.01443/balanced-polycubes-with-odd-multiplicity) proves minimality for multiplicity one.

The present computation shows **uniqueness across all volumes**. Eleven distinct positive areas summing to 66 must be exactly 1 to 11. Of 2,586 strip assignments at this surface area over the reduced representatives with eleven faces, only one isometry class survives. The unrestricted distinct-area problem above allows missing integers. These results concern an extension of the published problem. No claim of priority is made.

## Reproduce the results

Run from the repository root with Python 3.10 or later. All five checks use the standard library.

```sh
python3 census.py
python3 audit.py
python3 check.py
python3 families.py
python3 meshes.py
```

- `census.py` recomputes the templates and solutions, comparing both with the stored files. Use `--write` to regenerate the data.
- `audit.py` checks completeness using two-height diagrams and a separate width enumeration.
- `check.py` checks connectivity, face areas, boundary links and symmetry orbits of the six stored solids.
- `families.py` checks potential collisions in the linear area formulas, the exceptional volumes and sample staircases.
- `meshes.py` recovers the cubes from each binary STL and checks every oriented triangle.

Both data files contain one JSON object per line. Template identifiers start at 1 in file order. Widths are grouped by axis in x, y, z order. The solution coordinates are independently normalized to the smallest sorted list over all signed permutations. The six entries cover nine faces through volume 25, ten through 18 and eleven through 19. All finite exclusions rely on exhaustive computation.

To regenerate the figures and meshes, run `python3 models.py` with NumPy and Matplotlib. Run `pdflatex main.tex` twice from the paper directory to rebuild the manuscript.

OpenAI Codex assisted with the proof, computation, software, figures and manuscript. Code is under the [MIT License](LICENSE). Text, data, figures and models are under [CC BY 4.0](LICENSE-docs).
