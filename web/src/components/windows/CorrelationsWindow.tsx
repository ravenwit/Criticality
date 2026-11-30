// ============================================================================
// Window 3: 2D Structure Factor S(kx,ky), Spatial G(r) & Autocorrelation C(t)
// ============================================================================

import React, { useEffect, useRef } from 'react';
import { useSimulation } from '../../store/simulationStore';
import { FloatingWindow } from '../FloatingWindow';
import { ScientificPlot } from '../ScientificPlot';

export const CorrelationsWindow: React.FC = () => {
  const { latestAnalysis } = useSimulation();
  const sfCanvasRef = useRef<HTMLCanvasElement | null>(null);

  // Render 2D Structure Factor Diffractogram S(kx, ky)
  useEffect(() => {
    const canvas = sfCanvasRef.current;
    if (!canvas || !latestAnalysis) return;
    const { structureFactor, sfSize } = latestAnalysis;
    if (sfSize === 0 || structureFactor.length === 0) return;

    canvas.width = sfSize;
    canvas.height = sfSize;
    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    const img = ctx.createImageData(sfSize, sfSize);
    const data = img.data;
    let maxVal = 1e-6;
    for (let i = 0; i < structureFactor.length; i++) {
      if (structureFactor[i] > maxVal) maxVal = structureFactor[i];
    }

    for (let i = 0; i < structureFactor.length; i++) {
      const t = Math.min(1.0, structureFactor[i] / maxVal);
      // Inferno / Plasma inspired scientific colormap for k-space diffractogram
      const r = Math.round(12 + 243 * Math.pow(t, 0.75));
      const g = Math.round(10 + 210 * Math.pow(t, 1.55));
      const b = Math.round(35 + 185 * Math.sin(Math.PI * Math.min(0.95, t)));
      const p = i * 4;
      data[p] = r;
      data[p + 1] = g;
      data[p + 2] = b;
      data[p + 3] = 255;
    }
    ctx.putImageData(img, 0, 0);
  }, [latestAnalysis]);

  const xi = latestAnalysis?.xi ?? 0;
  const tauInt = latestAnalysis?.tauInt ?? 0.5;

  return (
    <FloatingWindow
      id="correlations"
      subtitle={`ξ_2nd=${xi.toFixed(2)} | τ_int=${tauInt.toFixed(2)}`}
    >
      {/* Top Row: 2D Structure Factor S(kx, ky) + Spatial Correlation G(r) */}
      <div
        style={{
          display: 'grid',
          gridTemplateColumns: '132px 1fr',
          gap: 10,
          alignItems: 'center',
        }}
      >
        <div
          style={{
            display: 'flex',
            flexDirection: 'column',
            alignItems: 'center',
            background: 'rgba(7, 11, 20, 0.75)',
            padding: 8,
            borderRadius: 8,
            border: '1px solid rgba(148, 163, 184, 0.16)',
          }}
        >
          <span
            style={{
              fontSize: 10,
              fontWeight: 600,
              color: '#cbd5e1',
              marginBottom: 5,
            }}
          >
            2D FFT log S(kx, ky)
          </span>
          <canvas
            ref={sfCanvasRef}
            style={{
              width: 112,
              height: 112,
              imageRendering: 'pixelated',
              borderRadius: 6,
              border: '1px solid rgba(56, 189, 248, 0.35)',
            }}
          />
          <span
            style={{
              fontSize: 9.5,
              color: '#64748b',
              marginTop: 4,
              fontFamily: '"JetBrains Mono", monospace',
            }}
          >
            k ∈ [-π, +π]²
          </span>
        </div>

        <ScientificPlot
          title={`Spatial Correlation G(r) [ξ_2nd = ${xi.toFixed(2)}]`}
          xLabel="Distance r (Lattice Units)"
          yLabel="G(r) / G(0)"
          height={152}
          yMinOverride={-0.2}
          yMaxOverride={1.05}
          series={[
            {
              label: 'G(r)',
              x: latestAnalysis?.corrR ?? [0],
              y: latestAnalysis?.corrG ?? [1],
              color: '#4ade80',
              showPoints: true,
            },
          ]}
        />
      </div>

      {/* Bottom Row: Time Autocorrelation C(t) with Madras-Sokal τ_int */}
      <ScientificPlot
        title={`Autocorrelation C(t) [Madras-Sokal τ_int = ${tauInt.toFixed(
          2
        )} sweeps]`}
        xLabel="Lag Time t (Sweeps)"
        yLabel="C(t)"
        height={145}
        yMinOverride={-0.15}
        yMaxOverride={1.05}
        series={[
          {
            label: 'C(t)',
            x: latestAnalysis?.autocorrT ?? [0],
            y: latestAnalysis?.autocorrC ?? [1],
            color: '#e879f9',
          },
        ]}
      />
    </FloatingWindow>
  );
};
