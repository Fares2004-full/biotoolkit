import { useState } from "react";

const W = 800;

export function RestrictionMap({ length, sites, cutOffset, fragments, origin = 1 }) {
  const x = (bp) => 20 + (bp / length) * (W - 40);
  const cuts = sites.map((p) => Math.min(length, p - 1 + cutOffset));
  const bounds = [0, ...cuts, length];
  return (
    <svg viewBox={`0 0 ${W} 110`} role="img" aria-label={`Restriction map with ${sites.length} sites`}>
      {fragments.map((size, i) => (
        <g key={i}>
          <rect className={i % 2 ? "frag alt" : "frag"} x={x(bounds[i]) + 1} y="48"
                width={Math.max(0, x(bounds[i + 1]) - x(bounds[i]) - 2)} height="20" rx="4">
            <title>{`Fragment ${i + 1}: ${size} bp`}</title>
          </rect>
          {x(bounds[i + 1]) - x(bounds[i]) > 44 && (
            <text x={(x(bounds[i]) + x(bounds[i + 1])) / 2} y="86" textAnchor="middle">{size} bp</text>
          )}
        </g>
      ))}
      {cuts.map((c, i) => (
        <g key={i}>
          <line className="cut" x1={x(c)} x2={x(c)} y1="30" y2="72" />
          <text x={x(c)} y={i % 2 ? 12 : 26} textAnchor="middle">{sites[i]}</text>
        </g>
      ))}
      <text x="20" y="104">{origin}</text>
      <text x={W - 20} y="104" textAnchor="end">{length}</text>
    </svg>
  );
}

export function GcPlot({ values, window }) {
  const [hover, setHover] = useState(null);
  const last = Math.max(1, values.length - 1);
  const x = (i) => 46 + (i / last) * (W - 66);
  const y = (v) => 190 - v * 170;
  const move = (e) => {
    const box = e.currentTarget.getBoundingClientRect();
    const px = ((e.clientX - box.left) / box.width) * W;
    setHover(Math.max(0, Math.min(values.length - 1, Math.round(((px - 46) / (W - 66)) * last))));
  };
  return (
    <>
      <svg viewBox={`0 0 ${W} 220`} role="img" aria-label="Sliding window GC content"
           onPointerMove={move} onPointerLeave={() => setHover(null)}>
        {[0, 0.25, 0.5, 0.75, 1].map((v) => (
          <g key={v}>
            <line className="grid" x1="46" x2={W - 20} y1={y(v)} y2={y(v)} />
            <text x="38" y={y(v) + 4} textAnchor="end">{v * 100}%</text>
          </g>
        ))}
        <polyline className="series" points={values.map((v, i) => `${x(i)},${y(v)}`).join(" ")} />
        {values.length === 1 && <circle className="dot" cx={x(0)} cy={y(values[0])} r="5" />}
        {hover !== null && (
          <g>
            <line className="cross" x1={x(hover)} x2={x(hover)} y1="20" y2="190" />
            <circle className="dot" cx={x(hover)} cy={y(values[hover])} r="5" />
          </g>
        )}
        <text x="46" y="212">1</text>
        <text x={W - 20} y="212" textAnchor="end">{values.length}</text>
      </svg>
      <p className="hint">
        {hover === null
          ? `Window of ${window} bp. x = window start position. Hover to read values.`
          : `Start ${hover + 1}: ${(values[hover] * 100).toFixed(1)}% GC`}
      </p>
    </>
  );
}

export function MotifLogo({ columns, info }) {
  const cw = 64;
  const width = 44 + columns.length * cw;
  return (
    <svg viewBox={`0 0 ${width} 200`} style={{ maxWidth: width * 1.3 }} role="img" aria-label="Motif sequence logo">
      {[0, 1, 2].map((bits) => (
        <text key={bits} x="30" y={174 - bits * 80} textAnchor="end">{bits}</text>
      ))}
      <line className="grid" x1="40" x2={width} y1="170" y2="170" />
      {columns.map((column, i) => {
        const total = Object.values(column).reduce((a, b) => a + b, 0);
        let top = 170;
        return (
          <g key={i}>
            {Object.entries(column)
              .filter(([, n]) => n > 0)
              .sort((a, b) => a[1] - b[1])
              .map(([base, n]) => {
                const h = (n / total) * info[i] * 80;
                top -= h;
                // 72px capital letters are about 52 units tall; scale to the height h.
                return (
                  <text key={base} className={`base ${base}`} textAnchor="middle"
                        transform={`translate(${44 + i * cw + cw / 2} ${top + h}) scale(1 ${h / 52})`}>
                    {base}
                    <title>{`Position ${i + 1}: ${base} ${n}/${total}`}</title>
                  </text>
                );
              })}
            <text x={44 + i * cw + cw / 2} y="190" textAnchor="middle">{i + 1}</text>
          </g>
        );
      })}
    </svg>
  );
}

export function Permutation({ start, steps, verb }) {
  const rows = [{ state: start }, ...steps];
  return (
    <div className="perm">
      {rows.map((row, r) => (
        <div className="perm-row" key={r}>
          <span className="perm-label">{r === 0 ? "start" : verb(row)}</span>
          {row.state.map((v, i) => (
            <span key={i} className={r && i + 1 >= row.from && i + 1 <= row.to ? "cell moved" : "cell"}>{v}</span>
          ))}
        </div>
      ))}
    </div>
  );
}
