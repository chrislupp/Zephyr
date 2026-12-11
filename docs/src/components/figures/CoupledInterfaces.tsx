import type { ReactNode } from "react";
import { Arrow, Box, PathArrow, styles as s } from "./primitives";

// Figure for guide/coupled-interfaces: what crosses the boundary between a
// structural framework and Zephyr, forward and in reverse.

const h = 52;

/** Deformed mesh in, strip loads out, cotangent seeds back and sensitivities returned. */
export function CouplingExchangeFigure(): ReactNode {
    const left = { x: 26, w: 196 };
    const right = { x: 430, w: 196 };
    const rows = [44, 132, 220, 308];
    const cy = (r: number) => rows[r] + h / 2;
    const gap = (left.x + left.w + right.x) / 2;
    const lMid = left.x + left.w / 2;
    const rMid = right.x + right.w / 2;
    return (
        <svg
            className={s.svg}
            viewBox="0 0 640 380"
            role="img"
            aria-label="Two columns: your framework on the left, Zephyr on the right. Forward: the framework passes the deformed mesh nodes; Zephyr solves and returns strip loads, which the framework transfers to the structure and iterates to a fixed point. Reverse: the framework's functional of the loads gives one seed per strip, force and moment; StripLoadAdjoint pulls the seeds back and returns cotangents for the mesh nodes, alpha and beta, and the controls, which the framework chains into its coupled derivatives."
        >
            <text className={s.small} x={lMid} y={22} textAnchor="middle">
                your framework
            </text>
            <text className={s.small} x={rMid} y={22} textAnchor="middle">
                Zephyr
            </text>

            <Box x={left.x} y={rows[0]} width={left.w} title="Structure" detail="deformed shape" />
            <Box x={left.x} y={rows[1]} width={left.w} title="Load transfer" detail="strips to structure" />
            <Box x={left.x} y={rows[2]} width={left.w} title="Functional J" detail="of the strip loads" />
            <Box x={left.x} y={rows[3]} width={left.w} title="Coupled derivatives" detail="your chain rule" tone="accent" />

            <Box x={right.x} y={rows[0]} width={right.w} title="Mesh and solve" detail="set_mesh, solve" mono />
            <Box x={right.x} y={rows[1]} width={right.w} title="Strip loads" detail="surface_loads" mono />
            <Box x={right.x} y={rows[2]} width={right.w} title="StripLoadAdjoint" detail="transposed solves" />
            <Box x={right.x} y={rows[3]} width={right.w} title="Cotangents" detail="nodes, α and β, controls" />

            <Arrow x1={left.x + left.w} y1={cy(0)} x2={right.x - 2} y2={cy(0)} />
            <text className={s.label} x={gap} y={cy(0) - 9} textAnchor="middle">
                node coordinates
            </text>
            <Arrow x1={rMid} y1={rows[0] + h} x2={rMid} y2={rows[1] - 2} />
            <Arrow x1={right.x} y1={cy(1)} x2={left.x + left.w + 2} y2={cy(1)} />
            <text className={s.label} x={gap} y={cy(1) - 9} textAnchor="middle">
                StripLoads, per strip
            </text>
            <PathArrow
                points={[
                    [left.x, cy(1)],
                    [left.x - 14, cy(1)],
                    [left.x - 14, cy(0)],
                    [left.x - 2, cy(0)],
                ]}
                size={6}
            />
            <Arrow x1={lMid} y1={rows[1] + h} x2={lMid} y2={rows[2] - 2} />

            <Arrow x1={left.x + left.w} y1={cy(2)} x2={right.x - 2} y2={cy(2)} className={s.connectorAccent} />
            <text className={s.accentText} x={gap} y={cy(2) - 9} textAnchor="middle">
                seeds, per strip
            </text>
            <text className={s.small} x={gap} y={cy(2) + 20} textAnchor="middle">
                force and moment
            </text>
            <Arrow x1={rMid} y1={rows[2] + h} x2={rMid} y2={rows[3] - 2} className={s.connectorAccent} />
            <Arrow x1={right.x} y1={cy(3)} x2={left.x + left.w + 2} y2={cy(3)} className={s.connectorAccent} />
            <text className={s.accentText} x={gap} y={cy(3) - 9} textAnchor="middle">
                sensitivities
            </text>
        </svg>
    );
}
