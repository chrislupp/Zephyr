import type { ReactNode } from "react";
import { Arrow, Marker, PathArrow, Sym, styles as s } from "./primitives";

// Figures for guide/stability-analysis: where the neutral point sits along the
// chord, and how the derivatives are grouped by input.

/** Side view of the reference chord with the moment reference point and the neutral point. */
export function NeutralPointFigure(): ReactNode {
    const le = 80;
    const chord = 480;
    const at = (fraction: number) => le + fraction * chord;
    const plate = 112;
    const axis = 176;
    const [ref, np] = [at(0.25), at(0.4)];
    const radius = 34;
    const arc = Array.from({ length: 15 }, (_, i) => {
        const angle = ((60 + (140 * i) / 14) * Math.PI) / 180;
        return [ref + radius * Math.cos(angle), plate - radius * Math.sin(angle)] as [number, number];
    });
    return (
        <svg
            className={s.svg}
            viewBox="0 0 640 272"
            role="img"
            aria-label="Side view of the reference chord with x pointing aft. The moment reference point sits at a quarter chord and the neutral point behind it. The lift increment from a change in angle of attack acts at the neutral point, which gives a nose-down pitching moment about the reference point. The distance between the two points is the static margin times the reference chord."
        >
            <rect className={s.raised} x={le} y={plate - 4} width={chord} height={8} rx={4} />
            <Arrow x1={np} y1={plate - 10} x2={np} y2={30} className={s.connectorAccent} />
            <text className={s.accentText} x={np + 10} y={42}>
                Δ<Sym base="L" /> from Δα
            </text>
            <PathArrow points={arc} className={s.connector} size={7} />
            <text className={s.label} x={ref - radius - 10} y={plate - 26} textAnchor="end">
                <Sym base="C" sub="mα" /> {"<"} 0
            </text>
            <Marker kind="ring" tone="ink" x={ref} y={plate} />
            <Marker kind="dot" tone="accent" x={np} y={plate} />

            <Arrow x1={le - 20} y1={axis} x2={604} y2={axis} className={s.axis} head={7} />
            <text className={s.label} x={612} y={axis + 4.5}>
                <tspan fontStyle="italic">x</tspan>
            </text>
            <text className={s.small} x={604} y={axis - 10} textAnchor="end">
                aft
            </text>
            {[
                [ref, <Sym key="r" base="x" sub="ref" />],
                [np, <Sym key="n" base="x" sub="np" />],
            ].map(([x, label]) => (
                <g key={x as number}>
                    <line className={`${s.faint} ${s.dashed}`} x1={x as number} x2={x as number} y1={plate + 8} y2={axis + 5} />
                    <text className={s.label} x={x as number} y={axis + 22} textAnchor="middle">
                        {label}
                    </text>
                </g>
            ))}
            <Arrow x1={ref} y1={axis + 40} x2={np} y2={axis + 40} className={s.accent} head={6} both />
            <text className={s.label} x={np + 10} y={axis + 44.5}>
                SM · <Sym base="c" sub="ref" />
            </text>
            <line className={s.tick} x1={le} x2={le + chord} y1={axis + 72} y2={axis + 72} />
            {[le, le + chord].map((x) => (
                <line key={x} className={s.tick} x1={x} x2={x} y1={axis + 66} y2={axis + 78} />
            ))}
            <text className={s.label} x={le + chord / 2} y={axis + 92} textAnchor="middle">
                <Sym base="c" sub="ref" />
            </text>
            <text className={s.small} x={le} y={plate - 14} textAnchor="middle">
                LE
            </text>
            <text className={s.small} x={le + chord} y={plate - 14} textAnchor="middle">
                TE
            </text>
        </svg>
    );
}

const inputs: { field: string; symbol: string }[] = [
    { field: "by_alpha", symbol: "α" },
    { field: "by_beta", symbol: "β" },
    { field: "by_roll_rate", symbol: "p" },
    { field: "by_pitch_rate", symbol: "q" },
    { field: "by_yaw_rate", symbol: "r" },
    { field: "control_derivatives", symbol: "δ" },
];

const outputs: { field: string; symbol: string }[] = [
    { field: "lift", symbol: "L" },
    { field: "drag", symbol: "D" },
    { field: "side", symbol: "Y" },
    { field: "roll", symbol: "l" },
    { field: "pitch", symbol: "m" },
    { field: "yaw", symbol: "n" },
];

/** The derivative table as rows of `Coefficients`, one row per input. */
export function DerivativeGroupingFigure(): ReactNode {
    const left = 186;
    const width = 72;
    const top = 58;
    const row = 34;
    const cx = (j: number) => left + width * j + width / 2;
    const highlighted = new Set(["by_alpha.lift", "by_beta.roll"]);
    return (
        <svg
            className={s.svg}
            viewBox={`0 0 640 ${top + inputs.length * row + 8}`}
            role="img"
            aria-label="A grid with one row per input, by_alpha, by_beta, by_roll_rate, by_pitch_rate, by_yaw_rate and the control derivatives, and one column per Coefficients field: lift, drag and side force, then roll, pitch and yaw moment. by_alpha.lift is C L alpha and by_beta.roll is C l beta."
        >
            <text className={s.small} x={cx(1)} y={16} textAnchor="middle">
                forces
            </text>
            <text className={s.small} x={cx(4)} y={16} textAnchor="middle">
                moments
            </text>
            <line className={s.tick} x1={left + 6} x2={left + 3 * width - 6} y1={24} y2={24} />
            <line className={s.tick} x1={left + 3 * width + 6} x2={left + 6 * width - 6} y1={24} y2={24} />
            {outputs.map((o, j) => (
                <text key={o.field} className={s.mono} x={cx(j)} y={44} textAnchor="middle">
                    .{o.field}
                </text>
            ))}
            {inputs.map((input, i) => {
                const y = top + i * row;
                return (
                    <g key={input.field}>
                        <rect className={s.box} x={left} y={y + 3} width={6 * width} height={row - 6} rx={5} />
                        <text className={s.monoStrong} x={left - 12} y={y + row / 2 + 4.5} textAnchor="end">
                            {input.field}
                        </text>
                        {outputs.map((o, j) => {
                            const on = highlighted.has(`${input.field}.${o.field}`);
                            return (
                                <g key={o.field}>
                                    {on && <rect className={s.highlight} x={left + width * j + 4} y={y + 6} width={width - 8} height={row - 12} rx={4} />}
                                    <text className={on ? s.accentText : s.label} x={cx(j)} y={y + row / 2 + 4.5} textAnchor="middle">
                                        <Sym base="C" sub={`${o.symbol}${input.symbol}`} />
                                    </text>
                                </g>
                            );
                        })}
                    </g>
                );
            })}
        </svg>
    );
}
