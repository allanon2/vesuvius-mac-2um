# Vesuvius Challenge tools on a Mac

Three pieces of work from running the [Vesuvius Challenge](https://scrollprize.org) tools on an Apple silicon Mac:

- **[Read a 2.4 µm segment on a Mac](mac-2um-guide.md):** run the released 2 µm ink model on published data, without an NVIDIA GPU, and check your map against the published one.
- **[Do better starting points give more repeatable traces?](starting-points/README.md):** a controlled test on three scrolls, a test of whether a repeatable trace is on the right sheet, and a test of villa's sheet lock. Scripts and all results included.
- **[Find the sheets next to a known one](next-sheet/README.md):** aligning the two scans of PHerc. 0846A around one sheet, then searching for its neighbours.

None of them reads new text.

## Licence

Our text and code are under the [MIT licence](LICENSE). One function is ported from another MIT project: see [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).

The scroll data, the ink maps in `mac-2um-guide.png` and the scan slice in `starting-points/repeatable-slip.png` are **not** MIT, and nor is anything here derived from that data, such as the coordinates in `starting-points/results/` and `next-sheet/results/`. They come from the Vesuvius Challenge under
[CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). See the [citation and licence notes](https://scrollprize.org/data#how-to-cite).

> Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge - CT Scans of Herculaneum Papyri*. Vesuvius Challenge.

Written with the help of an LLM (Claude).
