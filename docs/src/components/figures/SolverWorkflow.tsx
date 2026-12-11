import type { ReactNode } from "react";
import { Arrow, Box, PathArrow, Sym, styles as s } from "./primitives";

// Figures for guide/solver-workflow: the cached stages of a solve and the
// changes that invalidate each of them.

const column = { x: 236, width: 196 };
const rows = [20, 100, 180, 260, 340];
const height = 52;

/** One change, written as the API spells it, pointing at the stage it invalidates. */
function Trigger({ lines, y }: { lines: string[]; y: number }): ReactNode {
    const top = y + height / 2 - ((lines.length - 1) * 17) / 2;
    return (
        <g>
            {lines.map((line, i) => (
                <text key={line} className={s.mono} x={column.x - 26} y={top + i * 17 + 4} textAnchor="end">
                    {line}
                </text>
            ))}
            <Arrow x1={column.x - 20} y1={y + height / 2} x2={column.x - 2} y2={y + height / 2} className={s.connectorAccent} head={6} />
        </g>
    );
}

/** The solve pipeline, top to bottom, with each invalidating change pointed at its stage. */
export function SolverPipelineFigure(): ReactNode {
    const mid = column.x + column.width / 2;
    const right = column.x + column.width;
    const branch = { x: 464, width: 168 };
    const branchMid = branch.x + branch.width / 2;
    const branchY = rows[3];
    return (
        <svg
            className={s.svg}
            viewBox="0 0 640 412"
            role="img"
            aria-label="The solve pipeline from top to bottom: lattice, influence matrices A and V, LU factorization of A, six unit responses, and the combination for one flight condition. A side branch builds and factors a deflected matrix when controls are deflected. Changes point at the stage they invalidate: set_aircraft, set_mesh and mutate_mesh at the lattice; mach and set_symmetry at the influence matrices; set_reference_point at the unit responses; control deflections at the deflected factorization; alpha, beta and the rates at the combination only."
        >
            <Box x={column.x} y={rows[0]} width={column.width} title="Lattice" detail="panels, normals, strips" />
            <Box
                x={column.x}
                y={rows[1]}
                width={column.width}
                title="Influence matrices"
                detail={
                    <>
                        <Sym base="A" /> (N × N), <Sym base="V" /> (3N × N)
                    </>
                }
            />
            <Box
                x={column.x}
                y={rows[2]}
                width={column.width}
                title="LU factorization"
                detail={
                    <>
                        of <Sym base="A" />
                    </>
                }
            />
            <Box
                x={column.x}
                y={rows[3]}
                width={column.width}
                title="Six unit responses"
                detail={
                    <>
                        <Sym base="Γ" sub="u" italic={false} />, <Sym base="Γ" sub="v" italic={false} />, <Sym base="Γ" sub="w" italic={false} />,{" "}
                        <Sym base="Γ" sub="p" italic={false} />, <Sym base="Γ" sub="q" italic={false} />, <Sym base="Γ" sub="r" italic={false} />
                    </>
                }
            />
            <Box x={column.x} y={rows[4]} width={column.width} title="Combine" detail="Γ for this condition" tone="accent" />
            {rows.slice(0, -1).map((y) => (
                <Arrow key={y} x1={mid} y1={y + height} x2={mid} y2={y + 80 - 2} />
            ))}

            <Box x={branch.x} y={branchY} width={branch.width} title="Deflected LU" detail="from rotated normals" tone="quiet" />
            <PathArrow
                points={[
                    [right, rows[1] + height / 2],
                    [branch.x + branch.width - 20, rows[1] + height / 2],
                    [branch.x + branch.width - 20, branchY - 2],
                ]}
            />
            <PathArrow
                points={[
                    [branchMid, branchY + height],
                    [branchMid, rows[4] + height / 2],
                    [right + 2, rows[4] + height / 2],
                ]}
            />
            <text className={s.mono} x={branch.x + branch.width - 30} y={branchY - 14} textAnchor="end">
                control deflections
            </text>
            <Arrow x1={branch.x + branch.width - 92} y1={branchY - 9} x2={branch.x + branch.width - 92} y2={branchY - 1} className={s.connectorAccent} head={6} />

            <Trigger lines={["set_aircraft", "set_mesh", "mutate_mesh"]} y={rows[0]} />
            <Trigger lines={["mach", "set_symmetry"]} y={rows[1]} />
            <Trigger lines={["set_reference_point"]} y={rows[3]} />
            <Trigger lines={["alpha, beta, rates"]} y={rows[4]} />
        </svg>
    );
}
