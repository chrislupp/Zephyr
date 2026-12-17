import type { ReactNode } from "react";
import { convergence, wing } from "@site/src/data/figures/loads";
import { Chart, Sym, round, styles as s } from "./primitives";

// Figure for guide/loads, from the swept-wing convergence case.

/** Near-field and far-field induced drag against chordwise panel count. */
export function InducedDragConvergenceFigure(): ReactNode {
    const near = convergence.chordwisePanels.map((n, i) => [n, convergence.nearField[i]] as [number, number]);
    const far = convergence.chordwisePanels.map((n, i) => [n, convergence.farField[i]] as [number, number]);
    return (
        <Chart
            ariaLabel={`Induced drag coefficient against chordwise panel count, 1 to 32, log scale, for a ${wing.sweepDegrees} degree swept, tapered wing at ${wing.alpha} degrees. The far-field value is flat at about 0.00518 from one panel on. The near-field value starts at 0.00867 with one panel and falls slowly toward it, still 0.00568 at 32 panels.`}
            height={250}
            left={78}
            x={{ min: 1, max: 32, log: true, ticks: [1, 2, 4, 8, 16, 32], label: "Chordwise panels" }}
            y={{ min: 0.005, max: 0.009, ticks: [0.005, 0.006, 0.007, 0.008, 0.009], label: <Sym base="C" sub="Di" />, format: (v) => v.toFixed(3) }}
            series={[
                { points: near, tone: "ink", markers: "dot", label: "near field" },
                { points: far, tone: "accent", markers: "square", label: "far field (Trefftz)" },
            ]}
            legendColumns={2}
            overlay={(p) => {
                // Inset planform, full span, x aft down the page.
                const k = 15;
                const ox = p.left + p.width - 8 - wing.semispan * k;
                const oy = p.top + 18;
                const at = (x: number, y: number) => `${round(ox + y * k)},${round(oy + x * k)}`;
                const tipTe = wing.tipX + wing.tipChord;
                const points = [at(0, 0), at(wing.tipX, wing.semispan), at(tipTe, wing.semispan), at(wing.rootChord, 0), at(tipTe, -wing.semispan), at(wing.tipX, -wing.semispan)];
                return (
                    <g>
                        <polygon className={`${s.outline} ${s.accentSoft}`} points={points.join(" ")} />
                        <text className={s.small} x={ox} y={oy + tipTe * k + 20} textAnchor="middle">
                            {wing.sweepDegrees}° sweep · taper {round(wing.tipChord / wing.rootChord)} · α = {wing.alpha}°
                        </text>
                    </g>
                );
            }}
        />
    );
}
