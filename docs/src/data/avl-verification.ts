// The start page's "Verified" visual: spanwise loading on the uCRM transport
// wing, ucrm_17_40 (17 x 40 panels on the half model, alpha = 2 deg, M = 0),
// from Zephyr and from AVL. Both are real results, not an illustration.
//
// `avlLoading` sums the `circulation` vector of that case in
// `tests/fixtures/avl_reference/optvl.json` (AVL's solver, run through OptVL
// 2.1.1) over the 17 chordwise panels of each strip. `zephyrLoading` is the
// same sum over `AnalysisResult::circulation`, solved the way
// `tests/avl_reference.rs` solves it (`SolverMode::HalfWing`). The two
// circulation vectors differ by less than 3e-9 on every panel, which is below
// the six decimals kept here.
//
// Regenerate by re-running that solve with `Details { circulation, surface_loads }`
// and re-exporting: stations are each strip's quarter-chord y.

/** Semispan of the model, in the AVL file's length unit. */
export const semispan = 36.0000;

/** Spanwise position of each strip's quarter chord, root to tip. */
export const stations = [0.232704, 1.027204, 2.150796, 2.945297, 3.297138, 3.759317, 4.627931, 5.798211, 7.129004, 8.459797, 9.630077, 10.498691, 10.960871, 11.122133, 11.290064, 11.623653, 12.118391, 12.767587, 13.562461, 14.492265, 15.544423, 16.704708, 17.957429, 19.285644, 20.671393, 22.095934, 23.540004, 24.984074, 26.408616, 27.794364, 29.122579, 30.375300, 31.535585, 32.587744, 33.517547, 34.312421, 34.961617, 35.456355, 35.789945, 35.957875];

/** Strip circulation over freestream speed, from Zephyr. */
export const zephyrLoading = [2.108129, 2.091521, 2.033627, 1.976183, 1.936965, 1.893184, 1.815342, 1.704833, 1.571557, 1.434504, 1.315887, 1.233006, 1.193304, 1.174651, 1.157240, 1.132357, 1.103687, 1.074371, 1.046152, 1.020251, 0.997242, 0.977127, 0.959468, 0.943524, 0.928392, 0.913127, 0.896850, 0.878821, 0.858480, 0.835463, 0.809546, 0.780539, 0.748043, 0.711008, 0.666948, 0.610912, 0.535527, 0.435144, 0.312390, 0.183694];

/** The same quantity from AVL (OptVL 2.1.1). */
export const avlLoading = [2.108129, 2.091521, 2.033627, 1.976183, 1.936965, 1.893184, 1.815342, 1.704833, 1.571557, 1.434504, 1.315887, 1.233006, 1.193304, 1.174651, 1.157240, 1.132357, 1.103687, 1.074371, 1.046152, 1.020251, 0.997242, 0.977127, 0.959468, 0.943524, 0.928392, 0.913127, 0.896850, 0.878821, 0.858480, 0.835463, 0.809546, 0.780539, 0.748043, 0.711008, 0.666948, 0.610912, 0.535527, 0.435144, 0.312390, 0.183694];
