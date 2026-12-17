import type { ReactNode } from "react";
import { Arrow, Drawing, Pair, styles as s } from "./primitives";

// Schematics for guide/control-surfaces. The deflection is drawn larger than life.

/** A deflection rotates the normals aft of the hinge; the panels stay where they are. */
export function NormalRotationFigure(): ReactNode {
    const count = 6;
    const hinge = 0.7;
    const delta = (22 * Math.PI) / 180;
    const x0 = 40;
    const x1 = 520;
    const y = 112;
    const sx = (t: number) => x0 + t * (x1 - x0);
    const normal = 70;
    const panels = Array.from({ length: count }, (_, i) => {
        const [a, b] = [i / count, (i + 1) / count];
        const aft = Math.min(1, Math.max(0, (b - Math.max(a, hinge)) / (b - a)));
        return { a, b, control: a + 0.75 * (b - a), aft };
    });
    const hx = sx(hinge);
    const ghostEnd = [hx + (x1 - hx) * Math.cos(delta), y + (x1 - hx) * Math.sin(delta)];
    const partial = panels.find((p) => p.aft > 0 && p.aft < 1)!;
    return (
        <svg
            className={s.svg}
            viewBox="0 0 640 222"
            role="img"
            aria-label="Chordwise section of six panels with a hinge at 70 percent chord. The panels stay on the chord line. Panels ahead of the hinge keep their normals; the last panel's normal is rotated aft by the full deflection delta; the panel that straddles the hinge, 80 percent of it aft of the hinge, is rotated by 0.8 delta. A dashed outline shows the deflected flap the geometry does not take."
        >
            <line className={s.ghost} x1={hx} y1={y} x2={ghostEnd[0]} y2={ghostEnd[1]} />
            <text className={s.small} x={ghostEnd[0] + 8} y={ghostEnd[1] + 4}>
                not moved
            </text>
            <line className={s.ink} x1={x0} x2={x1} y1={y} y2={y} />
            {panels.map((p, i) => (
                <line key={i} className={s.tick} x1={sx(p.a)} x2={sx(p.a)} y1={y - 6} y2={y + 6} />
            ))}
            <line className={s.tick} x1={x1} x2={x1} y1={y - 6} y2={y + 6} />
            {panels.map((p, i) => {
                const angle = p.aft * delta;
                const cx = sx(p.control);
                const tip = [cx + normal * Math.sin(angle), y - normal * Math.cos(angle)];
                const turned = p.aft > 0;
                return (
                    <g key={`n${i}`}>
                        {turned && <line className={`${s.tick} ${s.dotted}`} x1={cx} x2={cx} y1={y} y2={y - normal} />}
                        <Arrow x1={cx} y1={y} x2={tip[0]} y2={tip[1]} className={turned ? s.connectorAccent : s.connector} />
                        <circle className={turned ? s.accentFill : s.mutedFill} cx={cx} cy={y} r={3.25} />
                        {turned && (
                            <text className={s.accentText} x={tip[0] + 4} y={tip[1] - 6} textAnchor="middle">
                                {p.aft === 1 ? "δ" : `${p.aft.toFixed(1)} δ`}
                            </text>
                        )}
                    </g>
                );
            })}
            <text className={s.label} x={sx(panels[1].control)} y={y - normal - 12} textAnchor="middle">
                normals unchanged
            </text>
            <path className={s.inkFill} d={`M${hx},${y + 2}L${hx - 7},${y + 14}L${hx + 7},${y + 14}Z`} />
            <text className={s.label} x={hx} y={y + 34} textAnchor="middle">
                hinge, 0.7 c
            </text>
            <line className={s.tick} x1={hx} x2={sx(partial.b)} y1={y + 52} y2={y + 52} />
            {[hx, sx(partial.b)].map((x) => (
                <line key={x} className={s.tick} x1={x} x2={x} y1={y + 47} y2={y + 57} />
            ))}
            <text className={s.small} x={(hx + sx(partial.b)) / 2} y={y + 72} textAnchor="middle">
                {Math.round(partial.aft * 100)} % of panel aft
            </text>
            <text className={s.small} x={x0 - 8} y={y + 4} textAnchor="end">
                LE
            </text>
            <text className={s.small} x={x1 + 8} y={y + 4}>
                TE
            </text>
        </svg>
    );
}

/** A mesh hinge is a node-row coordinate, so it follows the mesh when the mesh deforms. */
export function MaterialHingeFigure(): ReactNode {
    const nx = 4;
    const ny = 6;
    const hinge = 3;
    const span: [number, number] = [1, 6];
    const flat = (i: number, j: number): [number, number] => [i / nx, (3 * j) / ny];
    const bent = (i: number, j: number): [number, number] => {
        const y = (3 * j) / ny;
        const t = y / 3;
        const chord = 1 - 0.3 * t;
        return [0.55 * t * t + (chord * i) / nx, y - 0.06 * t * (i / nx)];
    };
    const grid = (nodeAt: (i: number, j: number) => [number, number], label: string, aria: string, indices: boolean) => (
        <Drawing u={[0, 3]} v={[0, 1.3]} width={420} margin={[38, 20, 34, 46]} ariaLabel={aria}>
            {(view) => {
                const p = (i: number, j: number) => view.at(nodeAt(i, j)[1], nodeAt(i, j)[0]).join(",");
                const active = [];
                for (let j = span[0]; j < span[1]; j += 1) {
                    for (let i = hinge; i < nx; i += 1) {
                        active.push(<polygon key={`${i}${j}`} className={s.highlight} points={[p(i, j), p(i, j + 1), p(i + 1, j + 1), p(i + 1, j)].join(" ")} />);
                    }
                }
                return (
                    <g>
                        {active}
                        {Array.from({ length: nx + 1 }, (_, i) => (
                            <polyline key={`r${i}`} className={s.panel} points={Array.from({ length: ny + 1 }, (_, j) => p(i, j)).join(" ")} />
                        ))}
                        {Array.from({ length: ny + 1 }, (_, j) => (
                            <polyline key={`c${j}`} className={s.panel} points={Array.from({ length: nx + 1 }, (_, i) => p(i, j)).join(" ")} />
                        ))}
                        <polyline className={s.accent} style={{ strokeWidth: 3 }} points={Array.from({ length: span[1] - span[0] + 1 }, (_, k) => p(hinge, span[0] + k)).join(" ")} />
                        {indices &&
                            Array.from({ length: nx + 1 }, (_, i) => {
                                const [x, y] = view.at(nodeAt(i, 0)[1], nodeAt(i, 0)[0]);
                                return (
                                    <text key={`i${i}`} className={i === hinge ? s.accentText : s.small} x={x - 10} y={y + 4} textAnchor="end">
                                        {i}
                                    </text>
                                );
                            })}
                        {indices &&
                            Array.from({ length: ny + 1 }, (_, j) => {
                                const [x, y] = view.at(nodeAt(0, j)[1], nodeAt(0, j)[0]);
                                return (
                                    <text key={`j${j}`} className={s.small} x={x} y={y - 10} textAnchor="middle">
                                        {j}
                                    </text>
                                );
                            })}
                        <text className={s.label} x={210} y={view.v(1.3) + 22} textAnchor="middle">
                            {label}
                        </text>
                    </g>
                );
            }}
        </Drawing>
    );
    return (
        <Pair>
            {grid(
                flat,
                "material grid: row i, station j",
                "A 4 by 6 panel mesh drawn as its index grid, chordwise node rows 0 to 4 down the page and spanwise stations 0 to 6 across. The hinge runs along node row 3 from station 1 to station 6, and the panels aft of it in strips 1 to 5 are highlighted.",
                true,
            )}
            {grid(
                bent,
                "deformed mesh, same hinge = 3.0",
                "The same mesh after a deformation that sweeps and shrinks it toward the tip. The hinge is still node row 3 and the same panels are highlighted: the hinge has moved with the nodes.",
                false,
            )}
        </Pair>
    );
}
