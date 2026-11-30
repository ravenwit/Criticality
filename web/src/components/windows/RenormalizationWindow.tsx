// ============================================================================
// Window 5: Real-Time Kadanoff Block-Spin Renormalization Group (RG) Tower
//           (`RenormalizationWindow.tsx`)
// ============================================================================

import React, { useEffect, useRef } from 'react';
import { RGLevelData } from '../../engine/types';
import { useSimulation } from '../../store/simulationStore';
import { FloatingWindow } from '../FloatingWindow';
import { ScientificPlot } from '../ScientificPlot';

const RGGridTile: React.FC<{ level: RGLevelData; stepIdx: number }> = ({
  level,
  stepIdx,
}) => {
  const canvasRef = useRef<HTMLCanvasElement | null>(null);

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const L = level.L;
    canvas.width = L;
    canvas.height = L;
    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    const img = ctx.createImageData(L, L);
    const data = img.data;
    const g = level.grid;
    for (let i = 0; i < g.length; i++) {
      const up = g[i] > 0;
      const p = i * 4;
      data[p] = up ? 14 : 20;
      data[p + 1] = up ? 218 : 26;
      data[p + 2] = up ? 240 : 46;
      data[p + 3] = 255;
    }
    ctx.putImageData(img, 0, 0);
  }, [level]);

  return (
    <div
      style={{
        display: 'flex',
        flexDirection: 'column',
        alignItems: 'center',
        background: 'rgba(7, 11, 20, 0.78)',
        padding: 6,
        borderRadius: 8,
        border: '1px solid rgba(148, 163, 184, 0.16)',
        flex: 1,
      }}
    >
      <span
        style={{
          fontSize: 9.5,
          fontWeight: 700,
          color: stepIdx === 0 ? '#38bdf8' : '#facc15',
          fontFamily: '"JetBrains Mono", monospace',
          marginBottom: 4,
        }}
      >
        b={Math.pow(2, stepIdx)} ({level.L}×{level.L})
      </span>
      <canvas
        ref={canvasRef}
        style={{
          width: 78,
          height: 78,
          imageRendering: 'pixelated',
          borderRadius: 5,
          border: '1px solid rgba(56, 189, 248, 0.3)',
        }}
      />
      <span
        style={{
          fontSize: 9.5,
          color: '#94a3b8',
          fontFamily: '"JetBrains Mono", monospace',
          marginTop: 4,
        }}
      >
        G₁={level.nnCorrelation.toFixed(2)}
      </span>
    </div>
  );
};

export const RenormalizationWindow: React.FC = () => {
  const { latestAnalysis } = useSimulation();
  const rgLevels = latestAnalysis?.rgLevels ?? [];

  const stepsX = rgLevels.map((_, i) => i);
  const corrsY = rgLevels.map((lv) => lv.nnCorrelation);

  return (
    <FloatingWindow
      id="renormalization"
      subtitle="L → L/2 → L/4 → L/8 Majority Decimation"
    >
      <div
        style={{
          fontSize: 11,
          color: '#cbd5e1',
          lineHeight: 1.35,
        }}
      >
        Coarse-grains 2×2 blocks via Kadanoff majority rule. At{' '}
        <strong style={{ color: '#facc15' }}>T = Tc</strong>, fluctuations are
        scale-invariant across decimation steps; for{' '}
        <strong style={{ color: '#38bdf8' }}>T &lt; Tc</strong> flow approaches{' '}
        <code>G₁ → +1</code> (T=0 fixed point), and for{' '}
        <strong style={{ color: '#a855f7' }}>T &gt; Tc</strong> flow decays to{' '}
        <code>G₁ → 0</code> (T=∞ fixed point).
      </div>

      {/* 4-Stage Block-Spin Visual Decimation Tower */}
      <div
        style={{
          display: 'flex',
          gap: 6,
          justifyContent: 'space-between',
        }}
      >
        {rgLevels.map((lv, idx) => (
          <RGGridTile key={idx} level={lv} stepIdx={idx} />
        ))}
      </div>

      {/* Renormalized Nearest-Neighbor Correlation Flow Plot */}
      <ScientificPlot
        title="Renormalization Group Flow of Nearest-Neighbor Correlation G^(k)(1)"
        xLabel="RG Decimation Step k (Scale Factor b = 2^k)"
        yLabel="G^(k)(1) = ⟨s_i s_j⟩"
        height={138}
        yMinOverride={-0.1}
        yMaxOverride={1.05}
        series={[
          {
            label: 'G^(k)(1)',
            x: stepsX,
            y: corrsY,
            color: '#facc15',
            showPoints: true,
          },
        ]}
      />
    </FloatingWindow>
  );
};
