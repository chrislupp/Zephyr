import type { ReactNode } from "react";
import { modes } from "@site/src/data/figures/stability-modes";
import { Chart, Pair, Sym, fixed, styles as s, type Axis, type Projection } from "./primitives";

// Figures for guide/dynamic-modes: the regions of the complex plane the mode
// classification assigns to each name.

const re: Axis = { min: -2, max: 1, ticks: [-2, -1.5, -1, -0.5, 0, 0.5, 1], label: <>Re <Sym base="λ" /> (1/s)</>, format: fixed(1) };
const im: Axis = { min: -2, max: 2, ticks: [-2, -1, 0, 1, 2], label: <>Im <Sym base="λ" /> (rad/s)</>, format: fixed(0) };

// Damping ratio above 0.1 means Re λ < −k |Im λ| with k = 0.1 / sqrt(1 − 0.1²).
const k = 0.1 / Math.sqrt(1 - 0.01);

const path = (p: Projection, points: [number, number][]) => points.map(([a, b]) => `${p.x(a)},${p.y(b)}`).join(" ");

function Longitudinal(p: Projection): ReactNode {
    const band = (sign: 1 | -1) => (
        <polygon
            key={`b${sign}`}
            className={s.boxQuiet}
            points={path(p, [
                [re.min, 0],
                [re.max, 0],
                [re.max, sign],
                [re.min, sign],
            ])}
        />
    );
    const short = (sign: 1 | -1) => (
        <polygon
            key={`s${sign}`}
            className={s.accentSoft}
            points={path(p, [
                [re.min, sign],
                [-k, sign],
                [-2 * k, 2 * sign],
                [re.min, 2 * sign],
            ])}
        />
    );
    return (
        <g>
            {band(1)}
            {band(-1)}
            {short(1)}
            {short(-1)}
            {[1, -1].map((sign) => (
                <g key={sign}>
                    <line className={`${s.faint} ${s.dashed}`} x1={p.x(re.min)} x2={p.x(re.max)} y1={p.y(sign)} y2={p.y(sign)} />
                    <line className={`${s.accent} ${s.dashed}`} x1={p.x(-k)} y1={p.y(sign)} x2={p.x(-2 * k)} y2={p.y(2 * sign)} />
                </g>
            ))}
            <line className={s.muted} style={{ strokeWidth: 4 }} x1={p.x(re.min)} x2={p.x(re.max)} y1={p.y(0)} y2={p.y(0)} />
        </g>
    );
}

function LongitudinalLabels(p: Projection): ReactNode {
    return (
        <g>
            <text className={s.accentText} x={p.x(-1.95)} y={p.y(1.62)}>
                short period
            </text>
            <text className={s.strong} x={p.x(-1.95)} y={p.y(0.62)}>
                phugoid
            </text>
            <text className={s.small} x={p.x(0.95)} y={p.y(1.62)} textAnchor="end">
                other
            </text>
            <text className={s.small} x={p.x(0.95)} y={p.y(0) - 7} textAnchor="end">
                other (real)
            </text>
            <text className={s.small} x={p.x(-2 * k) - 4} y={p.y(2) + 14} textAnchor="end">
                ζ = 0.1
            </text>
            <text className={s.label} x={p.x(0.95)} y={p.y(-1.8)} textAnchor="end">
                longitudinal
            </text>
        </g>
    );
}

function Lateral(p: Projection): ReactNode {
    return (
        <g>
            <rect className={s.accentSoft} x={p.x(re.min)} y={p.y(im.max)} width={p.width} height={p.height} />
            <line className={s.accent} style={{ strokeWidth: 4 }} x1={p.x(re.min)} x2={p.x(-0.5)} y1={p.y(0)} y2={p.y(0)} />
            <line className={s.ink} style={{ strokeWidth: 4 }} x1={p.x(-0.5)} x2={p.x(re.max)} y1={p.y(0)} y2={p.y(0)} />
        </g>
    );
}

function LateralLabels(p: Projection): ReactNode {
    return (
        <g>
            <text className={s.accentText} x={p.x(-1.95)} y={p.y(1.62)}>
                Dutch roll
            </text>
            <text className={s.accentText} x={p.x(-1.95)} y={p.y(0) - 9}>
                roll subsidence
            </text>
            <text className={s.strong} x={p.x(0.95)} y={p.y(0) - 9} textAnchor="end">
                spiral
            </text>
            <text className={s.label} x={p.x(0.95)} y={p.y(-1.8)} textAnchor="end">
                lateral
            </text>
        </g>
    );
}

/** The classification regions of the longitudinal and lateral systems in the complex plane. */
export function ModeRegionsFigure(): ReactNode {
    const points = modes.flatMap((m) => (m.im === 0 ? [[m.re, 0]] : [[m.re, m.im], [m.re, -m.im]])) as [number, number][];
    return (
        <Pair>
            <Chart
                ariaLabel={`Longitudinal classification regions in the complex plane. Oscillatory modes with imaginary part above 1 rad/s and damping ratio above 0.1 are short period; oscillatory modes with imaginary part below 1 rad/s are phugoid; the rest, including every real mode, are other. The stability_analysis example's eigenvalues are marked: a short-period pair at ${fixed(3)(modes[0].re)} ± ${fixed(3)(modes[0].im)}i and two real modes.`}
                width={420}
                height={250}
                left={56}
                zero
                x={re}
                y={im}
                under={Longitudinal}
                overlay={LongitudinalLabels}
                series={[{ points, tone: "ink", line: false, markers: "dot", label: "stability_analysis example" }]}
                legendColumns={1}
            />
            <Chart
                ariaLabel="Lateral classification regions in the complex plane. Every oscillatory mode is Dutch roll. A real mode with real part below minus 0.5 per second is roll subsidence; any other real mode is spiral."
                width={420}
                height={250}
                left={56}
                zero
                x={re}
                y={im}
                under={Lateral}
                overlay={LateralLabels}
                series={[]}
                legend={false}
            />
        </Pair>
    );
}
