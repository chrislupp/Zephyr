import type { ReactNode } from "react";
import { cost } from "@site/src/data/figures/automatic-differentiation";
import { Arrow, Box, Chart, Sym, styles as s } from "./primitives";

// Figures for guide/automatic-differentiation: the primal chain against the
// reverse chain, and what the reverse chain costs as the inputs multiply.

const T = ({ children }: { children: ReactNode }) => <tspan fontStyle="italic">{children}</tspan>;

/** The primal solve left to right, and the adjoint pulling one output back right to left. */
export function AdjointChainFigure(): ReactNode {
    const w = 142;
    const cols = [2, 167, 332, 497];
    const [top, bottom] = [36, 160];
    const h = 52;
    const mid = (c: number) => c + w / 2;
    return (
        <svg
            className={s.svg}
            viewBox="0 0 640 232"
            role="img"
            aria-label="Top row, the primal chain: inputs x, assembly of A of x and b of x, the solve of A gamma equals b, and the output J. Bottom row, the adjoint chain from right to left: the seed dJ by dGamma, one transposed solve A transpose lambda equals the seed using the same factorization, the implicit term, and dJ by dx for every input at once."
        >
            <text className={s.small} x={cols[0]} y={top - 12}>
                primal, once
            </text>
            <text className={s.small} x={cols[0]} y={bottom - 12} style={{ fill: "var(--z-accent-ink)" }}>
                adjoint, once per output
            </text>
            <Box x={cols[0]} y={top} width={w} title={<>Inputs <T>x</T></>} detail="nodes, sections, α …" />
            <Box x={cols[1]} y={top} width={w} title="Assemble" detail={<><Sym base="A" />(<T>x</T>), <Sym base="b" />(<T>x</T>)</>} />
            <Box x={cols[2]} y={top} width={w} title="Factor, solve" detail={<><Sym base="A" />Γ = <Sym base="b" /></>} />
            <Box x={cols[3]} y={top} width={w} title="Output" detail={<><Sym base="J" />(Γ, <T>x</T>)</>} />
            {[0, 1, 2].map((i) => (
                <Arrow key={i} x1={cols[i] + w} y1={top + h / 2} x2={cols[i + 1] - 2} y2={top + h / 2} />
            ))}

            <Box x={cols[3]} y={bottom} width={w} title="Seed" detail={<>∂<Sym base="J" /> / ∂Γ</>} tone="quiet" />
            <Box x={cols[2]} y={bottom} width={w} title="Transposed solve" detail={<><Sym base="A" /><tspan dy="-0.4em" fontSize="0.72em">T</tspan><tspan dy="0.4em">λ = ∂</tspan><Sym base="J" /> / ∂Γ</>} tone="quiet" />
            <Box x={cols[1]} y={bottom} width={w} title="Implicit term" detail={<>λ<tspan dy="-0.4em" fontSize="0.72em">T</tspan><tspan dy="0.4em">(∂</tspan><Sym base="b" /> − ∂<Sym base="A" /> Γ)</>} tone="quiet" />
            <Box x={cols[0]} y={bottom} width={w} title={<>d<Sym base="J" /> / d<T>x</T></>} detail="every input at once" tone="accent" />
            <Arrow x1={mid(cols[3])} y1={top + h} x2={mid(cols[3])} y2={bottom - 2} className={s.connectorAccent} />
            {[3, 2, 1].map((i) => (
                <Arrow key={i} x1={cols[i]} y1={bottom + h / 2} x2={cols[i - 1] + w + 2} y2={bottom + h / 2} className={s.connectorAccent} />
            ))}
            <line className={`${s.faint} ${s.dashed}`} x1={mid(cols[2])} x2={mid(cols[2])} y1={top + h} y2={bottom} />
            <text className={s.small} x={mid(cols[2]) + 6} y={(top + h + bottom) / 2 + 4}>
                same LU
            </text>
            <text className={s.small} x={mid(cols[0])} y={bottom + h + 18} textAnchor="middle">
                + explicit ∂<Sym base="J" /> / ∂<T>x</T> at fixed Γ
            </text>
        </svg>
    );
}

/** Factorizations for dCL/d(every node coordinate), measured, against one-sided finite differences. */
export function AdjointCostFigure(): ReactNode {
    const measured = cost.map((c) => [c.variables, c.factorizations] as [number, number]);
    const finite = [20, 2000].map((n) => [n, n + 1] as [number, number]);
    const first = cost[0];
    const last = cost[cost.length - 1];
    return (
        <Chart
            ariaLabel={`LU factorizations needed for the lift gradient with respect to every mesh-node coordinate, on a log-log scale. Measured adjoint path: one factorization at every size from ${first.variables} to ${last.variables} coordinates. One-sided finite differences would need N plus 1, growing in proportion.`}
            height={230}
            x={{ min: 20, max: 2000, log: true, ticks: [20, 50, 100, 200, 500, 1000, 2000], label: "Design variables N (mesh-node coordinates)" }}
            y={{ min: 0.5, max: 3000, log: true, ticks: [1, 10, 100, 1000], label: "LU factorizations" }}
            series={[
                { points: finite, tone: "muted", dash: "dashed", label: "finite differences, N + 1" },
                { points: measured, tone: "accent", markers: "dot", label: "adjoint, measured" },
            ]}
            legendColumns={2}
        />
    );
}
