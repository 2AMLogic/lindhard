# About and the clean-room rule

lindhard is a Monte Carlo engine for the transport of ions and electrons in
matter, named in tribute to Danish theoretical physicist **Jens Lindhard**
(1922–1997), whose dielectric function (1954), LSS stopping and range theory
with Morton Scharff and Hans E. Schiøtt (1963), and continuum crystal-channeling
theory (1965) established the physical foundations of ion implantation.

We also pay tribute to **James F. Ziegler**, together with Jochen P. Biersack
and Ulrik Littmark (*The Stopping and Range of Ions in Solids*, 1985): their
universal ZBL interatomic potential and four decades of **TRIM / SRIM** gave
semiconductor process engineers, accelerator physicists, and materials
scientists everywhere a shared workbench for thinking about ions in matter.

Every model in lindhard comes from published papers and cites its source where
it is implemented. The code is clean-room: nothing is ported from code whose
license does not allow it (including SRIM), and no tabulated output of other
programs is used as data. What may be ported, what may only be read about in
papers, and what may never enter the tree are set out as license tiers in
[`CONTRIBUTING.md`](https://github.com/2AMLogic/lindhard/blob/main/CONTRIBUTING.md),
together with the disclosure rules.

lindhard is released under the MIT license
([`LICENSE`](https://github.com/2AMLogic/lindhard/blob/main/LICENSE)). The
source is at <https://github.com/2AMLogic/lindhard>.
