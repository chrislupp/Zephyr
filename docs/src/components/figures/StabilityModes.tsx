import type { ReactNode } from "react";
import { derivatives, lattice, modes } from "@site/src/data/figures/stability-modes";
import LatticePlan, { PointMark } from "./LatticePlan";
import { Arrow, Chart, Marker, round, styles as s } from "./primitives";

// Figures for examples/stability-modes, from the example's own case.

const { momentReference, neutralPoint, staticMargin, chord } = derivatives;

/** The wing, and a magnified strip of its root chord around the two points. */
export function StabilityWingFigure(): ReactNode {
    const zoom = { left: 120, right: 600, from: 0.27, to: 0.31 };
    const zx = (x: number) => zoom.left + ((x - zoom.from) / (zoom.to - zoom.from)) * (zoom.right - zoom.left);
    return (
        <LatticePlan
            surfaces={[lattice[0]]}
            freestreamAt={-3.4}
            margin={[56, 24, 150, 24]}
            ariaLabel={`Plan view of the 8 m by 1.2 m rectangular wing with 4 by 12 panels. Below it, a magnified strip of the root chord between x = 0.27 and 0.31 m: the neutral point at ${neutralPoint.toFixed(4)} m lies just ahead of the moment reference at 0.3 m, a static margin of ${(100 * staticMargin).toFixed(2)} percent of chord.`}
        >
            {(view) => {
                const base = view.v(chord) + 70;
                const [refX, refY] = view.at(0, momentReference);
                return (
                    <g>
                        <PointMark view={view} x={momentReference} y={0} />
                        <line className={`${s.faint} ${s.dotted}`} x1={refX} y1={refY + 6} x2={zx(momentReference)} y2={base - 16} />
                        <text className={s.label} x={view.u(4)} y={view.v(0) - 12} textAnchor="end">
                            8 m × 1.2 m · 4 × 12 panels · α = 4°
                        </text>
                        <line className={s.axis} x1={zoom.left} x2={zoom.right} y1={base} y2={base} />
                        {[0.27, 0.28, 0.29, 0.3, 0.31].map((x) => (
                            <g key={x}>
                                <line className={s.tick} x1={zx(x)} x2={zx(x)} y1={base} y2={base + 6} />
                                <text className={s.small} x={zx(x)} y={base + 20} textAnchor="middle">
                                    {x.toFixed(2)}
                                </text>
                            </g>
                        ))}
                        <text className={s.small} x={zoom.right + 8} y={base + 4}>
                            x (m)
                        </text>
                        <Arrow x1={zx(momentReference)} y1={base - 26} x2={zx(neutralPoint) + 2} y2={base - 26} className={s.accent} head={7} />
                        <text className={s.accentText} x={(zx(momentReference) + zx(neutralPoint)) / 2} y={base - 36} textAnchor="middle">
                            SM = {(100 * staticMargin).toFixed(2).replace("-", "−")} % c
                        </text>
                        <circle className={s.accentFill} cx={zx(neutralPoint)} cy={base} r={5} />
                        <text className={s.accentText} x={zx(neutralPoint)} y={base + 44} textAnchor="middle">
                            neutral point
                        </text>
                        <circle className={`${s.ink} ${s.surfaceFill}`} cx={zx(momentReference)} cy={base} r={5} />
                        <text className={s.strong} x={zx(momentReference)} y={base + 44} textAnchor="middle">
                            moment reference
                        </text>
                    </g>
                );
            }}
        </LatticePlan>
    );
}

/** Longitudinal eigenvalues in the complex plane. */
export function StabilityEigenFigure(): ReactNode {
    const points = modes.flatMap((mode) => (mode.im !== 0 ? [mode, { ...mode, im: -mode.im }] : [mode]));
    const label = (mode: (typeof modes)[number]) => (mode.name === "Unknown" ? "real root" : mode.name.toLowerCase());
    return (
        <Chart
            ariaLabel="Longitudinal eigenvalues in the complex plane. A short-period pair at −0.72 ± 1.12i rad/s and a stable real root at −0.27 lie in the left half plane; a real root at +0.28 lies in the right half plane, so the wing alone is unstable in pitch."
            height={260}
            x={{ min: -1, max: 0.5, ticks: [-1, -0.75, -0.5, -0.25, 0, 0.25, 0.5], label: "Re λ (1/s)", format: (v) => (v === 0 ? "0" : v.toFixed(2).replace("-", "−")) }}
            y={{ min: -1.5, max: 1.5, ticks: [-1.5, -1, -0.5, 0, 0.5, 1, 1.5], label: "Im λ (rad/s)", format: (v) => (v === 0 ? "0" : v.toFixed(1).replace("-", "−")) }}
            series={[]}
            legend={false}
            under={(p) => (
                <g>
                    <rect className={s.accentSoft} x={p.x(0)} y={p.top} width={p.x(0.5) - p.x(0)} height={p.height} />
                    <line className={s.axis} x1={p.x(0)} x2={p.x(0)} y1={p.top} y2={p.top + p.height} />
                    <line className={s.tick} x1={p.left} x2={p.left + p.width} y1={p.y(0)} y2={p.y(0)} />
                    <text className={s.accentText} x={p.x(0.25)} y={p.top + p.height - 12} textAnchor="middle">
                        unstable
                    </text>
                    <text className={s.small} x={p.x(-0.97)} y={p.top + p.height - 12}>
                        stable
                    </text>
                </g>
            )}
            overlay={(p) => (
                <g>
                    {points.map((mode, i) => (
                        <g key={i}>
                            <Marker kind={mode.re > 0 ? "square" : "dot"} tone={mode.re > 0 ? "accent" : "ink"} x={p.x(mode.re)} y={p.y(mode.im)} />
                            {mode.im >= 0 && (
                                <text className={mode.re > 0 ? s.accentText : s.strong} x={round(p.x(mode.re))} y={round(p.y(mode.im)) - 12} textAnchor="middle">
                                    {label(mode)}
                                </text>
                            )}
                            {mode.im > 0 && (
                                <text className={s.small} x={round(p.x(mode.re)) + 12} y={round(p.y(mode.im)) + 4}>
                                    ζ = {mode.dampingRatio.toFixed(2)}
                                </text>
                            )}
                        </g>
                    ))}
                </g>
            )}
        />
    );
}
