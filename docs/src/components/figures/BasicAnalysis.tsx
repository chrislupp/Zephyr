import type { ReactNode } from "react";
import { lattice, loadingLift, spanLoading, sweep, reference } from "@site/src/data/figures/basic-analysis";
import { Arrow, Chart, Drawing, Pair, Sym, bounds, fixed, outline, planPoints, styles as s } from "./primitives";

// Figures for examples/basic-analysis, from the example's own case.

// The starboard half: the full 10:1 planform is too slender to show its panels.
const full = lattice[0];
const wing = { ...full, ny: full.ny / 2, panels: full.panels.filter((q) => q[1] >= -1e-9) };

/** Plan view of a lattice with a freestream arrow and span and chord dimensions. */
export function BasicLatticeFigure(): ReactNode {
    const [, x1, y0, y1] = bounds(wing.panels);
    return (
        <Drawing
            u={[y0, y1]}
            v={[0, x1]}
            margin={[56, 24, 64, 24]}
            ariaLabel="Plan view of the starboard half of the rectangular wing, 5 m semispan and 1 m chord, divided into 6 chordwise by 10 spanwise panels that crowd toward the tip and the leading and trailing edges."
        >
            {(view) => (
                <g>
                    {wing.panels.map((quad, index) => (
                        <polygon key={index} className={s.panel} points={planPoints(view, quad)} />
                    ))}
                    <polygon className={s.outline} points={outline(view, wing)} />
                    <Arrow x1={view.u(0.4)} y1={8} x2={view.u(0.4)} y2={view.v(0) - 8} className={s.ink} />
                    <text className={s.label} x={view.u(0.4) + 10} y={28}>
                        <Sym base="V" sub="∞" />
                    </text>
                    <line className={s.tick} x1={view.u(y0)} x2={view.u(y1)} y1={view.v(x1) + 24} y2={view.v(x1) + 24} />
                    {[y0, y1].map((y) => (
                        <line key={y} className={s.tick} x1={view.u(y)} x2={view.u(y)} y1={view.v(x1) + 18} y2={view.v(x1) + 30} />
                    ))}
                    <text className={s.label} x={view.u(y1 / 2)} y={view.v(x1) + 48} textAnchor="middle">
                        semispan {reference.span / 2} m · 6 × 10 panels on this half, cosine spaced in both directions
                    </text>
                    <text className={s.label} x={view.u(y1) - 4} y={view.v(0) - 10} textAnchor="end">
                        chord {reference.chord} m
                    </text>
                    <text className={s.small} x={view.u(0)} y={view.v(x1) + 14} textAnchor="middle">
                        y = 0
                    </text>
                </g>
            )}
        </Drawing>
    );
}

/** Lift curve and drag polar from the six-point sweep. */
export function BasicSweepFigure(): ReactNode {
    const aspectRatio = reference.span ** 2 / reference.area;
    const lift = sweep.alpha.map((a, i) => [a, sweep.lift[i]] as [number, number]);
    const polar = sweep.lift.map((cl, i) => [sweep.inducedDrag[i], cl] as [number, number]);
    const ideal = Array.from({ length: 41 }, (_, i) => {
        const cl = -0.2 + (0.9 * i) / 40;
        return [(cl * cl) / (Math.PI * aspectRatio), cl] as [number, number];
    });
    return (
        <Pair>
            <Chart
                ariaLabel="Lift coefficient against angle of attack: a straight line through the origin, from −0.17 at −2 degrees to 0.67 at 8 degrees."
                width={420}
                height={250}
                left={60}
                zero
                x={{ min: -2, max: 8, ticks: [-2, 0, 2, 4, 6, 8], label: "Angle of attack α (deg)" }}
                y={{ min: -0.2, max: 0.7, ticks: [-0.2, 0, 0.2, 0.4, 0.6], label: <Sym base="C" sub="L" />, format: fixed(1) }}
                series={[{ points: lift, tone: "ink", markers: "dot", label: "Zephyr" }]}
            />
            <Chart
                ariaLabel="Drag polar: induced drag against lift coefficient. The six solved points lie on a parabola just below the elliptic ideal, C_L squared over pi times aspect ratio."
                width={420}
                height={250}
                left={60}
                zero
                x={{ min: 0, max: 0.015, ticks: [0, 0.005, 0.01, 0.015], label: <><Sym base="C" sub="Di" /> (Trefftz plane)</>, format: (v) => (v === 0 ? "0" : v.toFixed(3)) }}
                y={{ min: -0.2, max: 0.7, ticks: [-0.2, 0, 0.2, 0.4, 0.6], label: <Sym base="C" sub="L" />, format: fixed(1) }}
                series={[
                    { points: ideal, tone: "accent", dash: "dashed", label: "elliptic ideal" },
                    { points: polar, tone: "ink", line: false, markers: "dot", label: "Zephyr" },
                ]}
                legendColumns={2}
            />
        </Pair>
    );
}

/** Spanwise loading at 6 degrees against the elliptic loading of the same lift. */
export function BasicSpanLoadingFigure(): ReactNode {
    const semispan = reference.span / 2;
    const rootLoading = (4 * reference.area * loadingLift) / (Math.PI * reference.span);
    const elliptic = Array.from({ length: 121 }, (_, i) => {
        const y = -semispan + (2 * semispan * i) / 120;
        return [y, rootLoading * Math.sqrt(Math.max(0, 1 - (y / semispan) ** 2))] as [number, number];
    });
    const solved = spanLoading.y.map((y, i) => [y, spanLoading.loading[i]] as [number, number]);
    return (
        <Chart
            ariaLabel="Spanwise loading c times c_l at 6 degrees across the 10 m span. The rectangular wing carries more load near the tips and less at the root than the elliptic loading of the same total lift."
            height={240}
            x={{ min: -5, max: 5, ticks: [-5, -2.5, 0, 2.5, 5], label: "Spanwise position y (m)", format: fixed(1) }}
            y={{ min: 0, max: 0.8, ticks: [0, 0.2, 0.4, 0.6, 0.8], label: <><tspan fontStyle="italic">c</tspan> · <Sym base="c" sub="ℓ" /> (m)</>, format: fixed(1) }}
            series={[
                { points: elliptic, tone: "accent", dash: "dashed", label: "elliptic, same lift" },
                { points: solved, tone: "ink", markers: "dot", label: "rectangular wing, 20 strips" },
            ]}
            legendColumns={2}
        />
    );
}
