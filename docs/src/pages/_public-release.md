# Copyright and License

This sheet carries the statements that govern Zephyr: where the code comes
from, who holds the copyright, the terms the software is distributed under, and
its public release clearance. It sits outside the versioned documentation, so it applies to every
version of the library.

## Origins

Zephyr started as a port of [AVL](https://web.mit.edu/drela/Public/web/avl/),
the vortex-lattice program by Mark Drela and Harold Youngren. The port took
[OptVL](https://github.com/joanibal/optvl), by Josh Anibal, as its starting
point instead of AVL itself, because OptVL already restructures AVL as a
pared-down library. That left little of AVL's interactive program to separate
from the analysis code: the solver, loads, stability derivatives, trim and
eigenmode analysis.

The first implementation was a C++ library, which release v0.2.0 still holds.
Zephyr is its Rust successor. It replaces OptVL's automatically differentiated
routines with hand-derived analytical adjoints, and it keeps AVL's geometry and
mass file formats and its sign and unit conventions. Like AVL and OptVL, it is
distributed under the GPL.

## Copyright

Copyright 2024-2026, Christopher A. Lupp.

## License

Zephyr is free software: you can redistribute it and/or modify it under the
terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later
version — `GPL-3.0-or-later`.

It is distributed in the hope that it will be useful, but **without any
warranty**, without even the implied warranty of merchantability or fitness for
a particular purpose. See the GNU General Public License for more details.

The full text is in the repository's
[`LICENSE`](https://github.com/chrislupp/Zephyr/blob/main/LICENSE) file.

## Distribution statement

**DISTRIBUTION STATEMENT A.** Approved for public release; distribution is
unlimited.

This work has been cleared for public release, distribution unlimited, case
number: AFRL-2026-2198.

The views expressed are those of the authors and do not reflect the official
guidance or position of the United States Government, the Department of
Defense or of the United States Air Force.

Statement from DoD: The Appearance of external hyperlinks does not constitute
endorsement by the United States Department of Defense (DoD) of the linked
websites, of the information, products, or services contained therein. The
DoD does not exercise any editorial, security, or other control over the
information you may find at these locations.
