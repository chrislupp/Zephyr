import type { ReactNode } from "react";
import { Arrow, Box, PathArrow, styles as s } from "./primitives";

// Figure 1 of examples/chord-optimization: the OpenMDAO model as a data flow.

const W = 118;
const GAP = 56;
const ROW = 150;
const H = 56;
const x = (k: number): number => k * (W + GAP);
const cx = (k: number): number => x(k) + W / 2;

export function ChordModelFigure(): ReactNode {
    return (
        <svg
            className={s.svg}
            viewBox="0 0 640 300"
            role="img"
            aria-label="The optimization model as a data flow. IPOPT, through OpenMDAO, sets the six chord control points and alpha. A B-spline turns the control points into chords at 21 stations; an execution component places the leading edge to keep the quarter-chord line straight; Zephyr's mesh discipline builds the mesh and reference area; Zephyr's VLM discipline returns CL and CDi. Both Zephyr disciplines run over Philote gRPC and supply analytical partial derivatives."
        >
            <Box x={x(0)} y={16} width={640} height={50} title="IPOPT, driven by OpenMDAO" detail="minimize CDi  ·  CL = 0.5  ·  reference_area = 10" mono />

            <Box x={x(0)} y={ROW} width={W} height={H} title="chord_spline" detail="6-point B-spline" />
            <Box x={x(1)} y={ROW} width={W} height={H} title="quarter_chord" detail="xle = −chord/4" mono />
            <Box x={x(2)} y={ROW} width={W} height={H} title="geometry" detail="MeshDiscipline" tone="accent" mono />
            <Box x={x(3)} y={ROW} width={W} height={H} title="aerodynamics" detail="VlmDiscipline" tone="accent" mono />

            {/* driver to model and back */}
            <Arrow x1={cx(0)} y1={66} x2={cx(0)} y2={ROW - 2} />
            <text className={s.mono} x={cx(0) + 8} y={112}>
                chord_cp
            </text>
            <Arrow x1={cx(3) - 26} y1={66} x2={cx(3) - 26} y2={ROW - 2} />
            <text className={s.mono} x={cx(3) - 34} y={112} textAnchor="end">
                alpha
            </text>
            <Arrow x1={cx(3) + 26} y1={ROW} x2={cx(3) + 26} y2={68} className={s.connectorAccent} />
            <text className={s.mono} x={cx(3) + 32} y={104}>
                CL,
            </text>
            <text className={s.mono} x={cx(3) + 32} y={120}>
                CDi
            </text>
            <Arrow x1={cx(2)} y1={ROW} x2={cx(2)} y2={68} className={s.connectorAccent} />
            <text className={s.mono} x={cx(2) - 8} y={112} textAnchor="end">
                reference_area
            </text>

            {/* along the row */}
            <Arrow x1={x(0) + W} y1={ROW + H / 2} x2={x(1) - 2} y2={ROW + H / 2} />
            <text className={s.mono} x={x(0) + W + GAP / 2} y={ROW + H / 2 - 8} textAnchor="middle">
                chord
            </text>
            <Arrow x1={x(1) + W} y1={ROW + H / 2} x2={x(2) - 2} y2={ROW + H / 2} />
            <text className={s.mono} x={x(1) + W + GAP / 2} y={ROW + H / 2 - 8} textAnchor="middle">
                xle
            </text>
            <Arrow x1={x(2) + W} y1={ROW + H / 2} x2={x(3) - 2} y2={ROW + H / 2} />
            <text className={s.mono} x={x(2) + W + GAP / 2} y={ROW + H / 2 - 8} textAnchor="middle">
                mesh
            </text>
            <PathArrow
                points={[
                    [cx(0), ROW + H],
                    [cx(0), ROW + H + 26],
                    [cx(2) - 24, ROW + H + 26],
                    [cx(2) - 24, ROW + H + 2],
                ]}
            />
            <text className={s.mono} x={cx(1)} y={ROW + H + 20} textAnchor="middle">
                chord
            </text>

            {/* the Zephyr side */}
            <line className={s.accent} x1={x(2)} x2={640} y1={ROW + H + 50} y2={ROW + H + 50} />
            <text className={s.accentText} x={(x(2) + 640) / 2} y={ROW + H + 72} textAnchor="middle">
                Zephyr, over Philote gRPC
            </text>
        </svg>
    );
}
