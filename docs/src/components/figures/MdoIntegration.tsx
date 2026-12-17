import type { ReactNode } from "react";
import { Arrow, styles as s } from "./primitives";

// Figure for guide/mdo-integration: the framework, the Philote transport, and
// the two explicit Zephyr disciplines it connects.

type Lines = { text: string; className: string }[];

function Node({ x, y, width, height, title, lines, tone = "plain" }: { x: number; y: number; width: number; height: number; title: string; lines: Lines; tone?: "plain" | "quiet" }): ReactNode {
    return (
        <g>
            <rect className={tone === "quiet" ? s.boxQuiet : s.box} x={x} y={y} width={width} height={height} rx={6} />
            <text className={s.strong} x={x + 16} y={y + 26}>
                {title}
            </text>
            {lines.map((line, i) => (
                <text key={line.text} className={line.className} x={x + 16} y={y + 50 + i * 19}>
                    {line.text}
                </text>
            ))}
        </g>
    );
}

/** An optimizer driving the mesh and VLM disciplines over gRPC, with the framework wiring them together. */
export function PhiloteArchitectureFigure(): ReactNode {
    const fw = { x: 8, y: 20, w: 170, h: 324 };
    const disc = { x: 418, w: 214 };
    const mesh = { y: 20, h: 118 };
    const vlm = { y: 172, h: 172 };
    const [a, b] = [fw.x + fw.w, disc.x];
    const mid = (a + b) / 2;
    const lane = { x: mid - 46, w: 92 };
    const label = (y: number, text: string, accent = false) => (
        <text className={accent ? s.accentText : s.label} x={mid} y={y} textAnchor="middle">
            {text}
        </text>
    );
    return (
        <svg
            className={s.svg}
            viewBox="0 0 640 372"
            role="img"
            aria-label="An MDO framework with its optimizer talks over Philote gRPC to two explicit Zephyr disciplines. It sends section parameters to the mesh discipline, which returns mesh nodes and reference quantities. The framework connects those, with the flight condition and controls, to the VLM discipline, which returns functions such as CL, CD and Fz and any solved trim variables, together with their analytical partials."
        >
            <rect className={s.accentSoft} x={lane.x} y={8} width={lane.w} height={348} rx={4} />
            <text className={s.small} x={mid} y={366} textAnchor="middle">
                Philote gRPC
            </text>

            <Node
                x={fw.x}
                y={fw.y}
                width={fw.w}
                height={fw.h}
                title="MDO framework"
                tone="quiet"
                lines={[
                    { text: "optimizer", className: s.label },
                    { text: "connections", className: s.label },
                    { text: "coupling, atmosphere,", className: s.label },
                    { text: "propulsion, gravity", className: s.label },
                ]}
            />
            <Node
                x={disc.x}
                y={mesh.y}
                width={disc.w}
                height={mesh.h}
                title="MeshDiscipline"
                lines={[
                    { text: "philote_mesh_server", className: s.mono },
                    { text: "sections to structured mesh", className: s.small },
                ]}
            />
            <Node
                x={disc.x}
                y={vlm.y}
                width={disc.w}
                height={vlm.h}
                title="VlmDiscipline"
                lines={[
                    { text: "philote_vlm_server", className: s.mono },
                    { text: "solve, optional internal trim", className: s.small },
                    { text: "options: outputs, trim,", className: s.small },
                    { text: "analysis_*, mirror_reuse,", className: s.small },
                    { text: "symmetric_factorization", className: s.small },
                ]}
            />

            <Arrow x1={a} y1={48} x2={b - 2} y2={48} />
            {label(40, "section parameters")}
            <Arrow x1={b} y1={104} x2={a + 2} y2={104} />
            {label(96, "nodes, reference")}

            <Arrow x1={a} y1={214} x2={b - 2} y2={214} />
            {label(184, "nodes, reference,")}
            <text className={s.label} x={mid} y={204} textAnchor="middle">
                α, β, Mach, q, rates, controls
            </text>
            <Arrow x1={b} y1={272} x2={a + 2} y2={272} />
            {label(264, "functions, trim states")}
            <Arrow x1={b} y1={318} x2={a + 2} y2={318} className={s.connectorAccent} />
            {label(310, "analytical partials", true)}
        </svg>
    );
}
