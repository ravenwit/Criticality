// ============================================================================
// Reusable High-DPI Scientific SVG Line / Scatter Chart (`ScientificPlot.tsx`)
// ============================================================================

import React from 'react';

export interface PlotSeries {
  label: string;
  x: number[];
  y: number[];
  color: string;
  dashed?: boolean;
  showPoints?: boolean;
}

interface ScientificPlotProps {
  title?: string;
  xLabel: string;
  yLabel: string;
  series: PlotSeries[];
  verticalMarkerX?: number;
  verticalMarkerLabel?: string;
  height?: number;
  yMinOverride?: number;
  yMaxOverride?: number;
}

export const ScientificPlot: React.FC<ScientificPlotProps> = ({
  title,
  xLabel,
  yLabel,
  series,
  verticalMarkerX,
  verticalMarkerLabel,
  height = 175,
  yMinOverride,
  yMaxOverride,
}) => {
  const width = 390;
  const padL = 44;
  const padR = 14;
  const padT = title ? 22 : 12;
  const padB = 26;
  const plotW = width - padL - padR;
  const plotH = height - padT - padB;

  let minX = Infinity;
  let maxX = -Infinity;
  let minY = yMinOverride !== undefined ? yMinOverride : Infinity;
  let maxY = yMaxOverride !== undefined ? yMaxOverride : -Infinity;

  for (const s of series) {
    for (let i = 0; i < s.x.length; i++) {
      const xv = s.x[i];
      const yv = s.y[i];
      if (!Number.isFinite(xv) || !Number.isFinite(yv)) continue;
      if (xv < minX) minX = xv;
      if (xv > maxX) maxX = xv;
      if (yMinOverride === undefined && yv < minY) minY = yv;
      if (yMaxOverride === undefined && yv > maxY) maxY = yv;
    }
  }

  if (!Number.isFinite(minX) || minX === maxX) {
    minX = 0;
    maxX = 1;
  }
  if (!Number.isFinite(minY) || Math.abs(maxY - minY) < 1e-9) {
    minY = (Number.isFinite(minY) ? minY : 0) - 0.5;
    maxY = minY + 1.0;
  } else if (yMinOverride === undefined && yMaxOverride === undefined) {
    const span = maxY - minY;
    minY -= span * 0.06;
    maxY += span * 0.08;
  }

  const toScreenX = (x: number) =>
    padL + ((x - minX) / Math.max(1e-12, maxX - minX)) * plotW;
  const toScreenY = (y: number) =>
    padT + plotH - ((y - minY) / Math.max(1e-12, maxY - minY)) * plotH;

  const yTicks = [minY, 0.5 * (minY + maxY), maxY];
  const xTicks = [minX, 0.5 * (minX + maxX), maxX];

  return (
    <svg
      viewBox={`0 0 ${width} ${height}`}
      style={{
        width: '100%',
        height: 'auto',
        background: 'rgba(7, 11, 20, 0.72)',
        borderRadius: 8,
        border: '1px solid rgba(148, 163, 184, 0.14)',
        overflow: 'visible',
      }}
    >
      {title && (
        <text
          x={padL}
          y={14}
          fill="#cbd5e1"
          fontSize={10.5}
          fontWeight={600}
          fontFamily="Inter, sans-serif"
        >
          {title}
        </text>
      )}

      {/* Legend */}
      {series.length > 1 && (
        <g transform={`translate(${width - padR - 4}, ${padT - 8})`}>
          {series.map((s, idx) => (
            <g
              key={s.label}
              transform={`translate(${-idx * 68}, 0)`}
              style={{ textAnchor: 'end' }}
            >
              <text
                x={0}
                y={0}
                fill={s.color}
                fontSize={9.5}
                fontWeight={600}
                fontFamily='"JetBrains Mono", monospace'
              >
                ● {s.label}
              </text>
            </g>
          ))}
        </g>
      )}

      {/* Grid lines */}
      {yTicks.map((yt, idx) => {
        const sy = toScreenY(yt);
        return (
          <g key={idx}>
            <line
              x1={padL}
              y1={sy}
              x2={padL + plotW}
              y2={sy}
              stroke="rgba(148, 163, 184, 0.12)"
              strokeDasharray="3,3"
            />
            <text
              x={padL - 5}
              y={sy + 3}
              textAnchor="end"
              fill="#64748b"
              fontSize={9}
              fontFamily='"JetBrains Mono", monospace'
            >
              {Math.abs(yt) >= 100
                ? yt.toFixed(0)
                : Math.abs(yt) >= 10
                ? yt.toFixed(1)
                : yt.toFixed(2)}
            </text>
          </g>
        );
      })}

      {xTicks.map((xt, idx) => {
        const sx = toScreenX(xt);
        return (
          <text
            key={idx}
            x={sx}
            y={padT + plotH + 13}
            textAnchor="middle"
            fill="#64748b"
            fontSize={9}
            fontFamily='"JetBrains Mono", monospace'
          >
            {Math.abs(xt) >= 100 ? xt.toFixed(0) : xt.toFixed(2)}
          </text>
        );
      })}

      {/* Vertical Critical Temperature Marker */}
      {verticalMarkerX !== undefined &&
        verticalMarkerX >= minX &&
        verticalMarkerX <= maxX && (
          <g>
            <line
              x1={toScreenX(verticalMarkerX)}
              y1={padT}
              x2={toScreenX(verticalMarkerX)}
              y2={padT + plotH}
              stroke="#facc15"
              strokeWidth={1.2}
              strokeDasharray="4,3"
            />
            {verticalMarkerLabel && (
              <text
                x={toScreenX(verticalMarkerX) + 4}
                y={padT + 10}
                fill="#facc15"
                fontSize={9}
                fontWeight={600}
                fontFamily='"JetBrains Mono", monospace'
              >
                {verticalMarkerLabel}
              </text>
            )}
          </g>
        )}

      {/* Data Series */}
      {series.map((s) => {
        if (s.x.length === 0) return null;
        const pts: string[] = [];
        for (let i = 0; i < s.x.length; i++) {
          const xv = s.x[i];
          const yv = s.y[i];
          if (Number.isFinite(xv) && Number.isFinite(yv)) {
            pts.push(`${toScreenX(xv).toFixed(1)},${toScreenY(yv).toFixed(1)}`);
          }
        }
        return (
          <g key={s.label}>
            {pts.length > 1 && (
              <polyline
                fill="none"
                stroke={s.color}
                strokeWidth={1.75}
                strokeDasharray={s.dashed ? '4,3' : undefined}
                points={pts.join(' ')}
              />
            )}
            {s.showPoints &&
              s.x.map((xv, i) => {
                const yv = s.y[i];
                if (!Number.isFinite(xv) || !Number.isFinite(yv)) return null;
                return (
                  <circle
                    key={i}
                    cx={toScreenX(xv)}
                    cy={toScreenY(yv)}
                    r={2.3}
                    fill={s.color}
                  />
                );
              })}
          </g>
        );
      })}

      {/* Axis Titles */}
      <text
        x={padL + plotW * 0.5}
        y={height - 3}
        textAnchor="middle"
        fill="#94a3b8"
        fontSize={9.5}
        fontWeight={500}
      >
        {xLabel}
      </text>
      <text
        x={10}
        y={padT + plotH * 0.5}
        textAnchor="middle"
        fill="#94a3b8"
        fontSize={9.5}
        fontWeight={500}
        transform={`rotate(-90, 10, ${padT + plotH * 0.5})`}
      >
        {yLabel}
      </text>
    </svg>
  );
};
