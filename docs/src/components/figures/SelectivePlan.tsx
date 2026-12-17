import type { ReactNode } from "react";
import { Arrow, Box, PathArrow, Sym, styles as s } from "./primitives";

// Figure for guide/selective-analysis: the stages a request can reach and the
// outputs that need each of them. A stage runs only if some requested output
// (or a gradient of one) sits below it.

const w = 148;
const h = 52;
const cols = [0, 164, 328, 492];
const mid = (c: number) => c + w / 2;

function Outputs({ x, y, children }: { x: number; y: number; children: ReactNode[] }): ReactNode {
    return (
        <g>
            {children.map((child, i) => (
                <text key={i} className={s.label} x={x} y={y + i * 20} textAnchor="middle">
                    {child}
                </text>
            ))}
        </g>
    );
}

/** Stage dependencies of `analysis::Analysis`, from assembly down to the outputs. */
export function SelectivePlanFigure(): ReactNode {
    const rows = { lu: 8, gamma: 86, bus: 164, first: 182, second: 262, out: 344 };
    const centre = 320;
    return (
        <svg
            className={s.svg}
            viewBox="0 0 640 400"
            role="img"
            aria-label="Stage dependencies of a selective analysis. Influence assembly and factorization lead to the circulation. From the circulation, two branches: the velocity operator and near-field forces, which give CL, CD, CY, near-field induced drag and viscous drag, with moment sums after the forces for Cl, Cm and Cn; strip circulation for far-field lift and side force, followed by the Trefftz interactions only for far-field induced drag and span efficiency. Gradients add one adjoint solve per differentiated output."
        >
            <Box x={centre - w / 2} y={rows.lu} width={w} title="Influence + LU" detail="normalwash only" />
            <Box x={centre - w / 2} y={rows.gamma} width={w} title="Circulation Γ" detail="one primal solve" />
            <Arrow x1={centre} y1={rows.lu + h} x2={centre} y2={rows.gamma - 2} />

            <Box x={cols[3]} y={rows.gamma} width={w} title="Adjoint" detail="one per gradient output" tone="quiet" />
            <Arrow x1={centre + w / 2} y1={rows.gamma + h / 2} x2={cols[3] - 2} y2={rows.gamma + h / 2} className={s.connectorAccent} />

            <line className={s.connector} x1={centre} y1={rows.gamma + h} x2={centre} y2={rows.bus} />
            <line className={s.connector} x1={mid(cols[0])} y1={rows.bus} x2={mid(cols[2])} y2={rows.bus} />
            {[0, 2].map((c) => (
                <Arrow key={c} x1={mid(cols[c])} y1={rows.bus} x2={mid(cols[c])} y2={rows.first - 2} />
            ))}

            <Box
                x={cols[0]}
                y={rows.first}
                width={w}
                title="Velocity operator"
                detail={
                    <>
                        <Sym base="V" />, 3N × N
                    </>
                }
            />
            <Box x={cols[0]} y={rows.second} width={w} title="Near-field forces" detail="local velocities" />
            <Box x={cols[1]} y={rows.second} width={w} title="Moment sums" detail="about the reference" />
            <Box x={cols[2]} y={rows.first} width={w} title="Strip circulation" detail="summed per strip" />
            <Box x={cols[3]} y={rows.second} width={w} title="Trefftz pairs" detail="strip interactions" />
            <PathArrow
                points={[
                    [cols[2] + w, rows.first + h / 2],
                    [mid(cols[3]), rows.first + h / 2],
                    [mid(cols[3]), rows.second - 2],
                ]}
            />
            <Arrow x1={mid(cols[0])} y1={rows.first + h} x2={mid(cols[0])} y2={rows.second - 2} />
            <Arrow x1={cols[0] + w} y1={rows.second + h / 2} x2={cols[1] - 2} y2={rows.second + h / 2} />
            {[0, 1].map((c) => (
                <Arrow key={c} x1={mid(cols[c])} y1={rows.second + h} x2={mid(cols[c])} y2={rows.out - 18} className={s.connectorAccent} head={6} />
            ))}
            <PathArrow
                className={s.connectorAccent}
                size={6}
                points={[
                    [mid(cols[2]), rows.first + h],
                    [mid(cols[2]), rows.out - 18],
                ]}
            />
            <PathArrow
                className={s.connectorAccent}
                size={6}
                points={[
                    [mid(cols[3]), rows.second + h],
                    [mid(cols[3]), rows.out - 18],
                ]}
            />

            <Outputs x={mid(cols[0])} y={rows.out}>
                {[
                    <>
                        <Sym base="C" sub="L" />, <Sym base="C" sub="D" />, <Sym base="C" sub="Y" />
                    </>,
                    <>
                        <Sym base="C" sub="Di" /> near, <Sym base="C" sub="Dv" />
                    </>,
                ]}
            </Outputs>
            <Outputs x={mid(cols[1])} y={rows.out}>
                {[
                    <>
                        <Sym base="C" sub="l" />, <Sym base="C" sub="m" />, <Sym base="C" sub="n" />
                    </>,
                ]}
            </Outputs>
            <Outputs x={mid(cols[2])} y={rows.out}>
                {[
                    <>
                        <Sym base="C" sub="L" /> far, <Sym base="C" sub="Y" /> far
                    </>,
                ]}
            </Outputs>
            <Outputs x={mid(cols[3])} y={rows.out}>
                {[
                    <>
                        <Sym base="C" sub="Di" />, <Sym base="e" />
                    </>,
                ]}
            </Outputs>
        </svg>
    );
}
