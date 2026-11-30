// ============================================================================
// Window 4: Finite-Size Scaling (FSS), Binder Cumulant Crossing &
//           Interactive Universal Data Collapse Lab (`FSSCollapseWindow.tsx`)
// ============================================================================

import React, { useEffect, useMemo, useState } from 'react';
import {
  computeCollapseDispersion,
  extractFSSEstimates,
} from '../../engine/analysis';
import { EXACT_TC } from '../../engine/types';
import { useSimulation } from '../../store/simulationStore';
import { FloatingWindow } from '../FloatingWindow';
import { PlotSeries, ScientificPlot } from '../ScientificPlot';

const SIZE_COLORS = ['#38bdf8', '#4ade80', '#facc15', '#f43f5e', '#e879f9'];

export const FSSCollapseWindow: React.FC = () => {
  const {
    params,
    presetDatasets,
    liveSweepDatasets,
    useLiveSweepData,
    setUseLiveSweepData,
    isSweeping,
    sweepProgress,
    startLiveSweep,
    abortLiveSweep,
  } = useSimulation();

  const exactTc = EXACT_TC[params.lattice];
  const [collapseTc, setCollapseTc] = useState<number>(exactTc);
  const [betaNu, setBetaNu] = useState<number>(0.125); // 2D Ising exact β/ν = 1/8 = 0.125
  const [gammaNu, setGammaNu] = useState<number>(1.75); // 2D Ising exact γ/ν = 7/4 = 1.75
  const [invNu, setInvNu] = useState<number>(1.0); // 2D Ising exact 1/ν = 1.0
  const [viewMode, setViewMode] = useState<'binder' | 'collapseM' | 'collapseChi'>('collapseM');

  useEffect(() => {
    setCollapseTc(Number(EXACT_TC[params.lattice].toFixed(4)));
    setBetaNu(0.125);
    setGammaNu(1.75);
    setInvNu(1.0);
  }, [params.lattice]);

  const activeDatasets = useMemo(() => {
    return useLiveSweepData && liveSweepDatasets.length > 0
      ? liveSweepDatasets
      : presetDatasets[params.lattice] || [];
  }, [useLiveSweepData, liveSweepDatasets, presetDatasets, params.lattice]);

  const fssEst = useMemo(
    () => extractFSSEstimates(activeDatasets),
    [activeDatasets]
  );

  const dispersion = useMemo(
    () =>
      computeCollapseDispersion(
        activeDatasets,
        collapseTc,
        betaNu,
        gammaNu,
        invNu
      ),
    [activeDatasets, collapseTc, betaNu, gammaNu, invNu]
  );

  const plotSeries: PlotSeries[] = useMemo(() => {
    return activeDatasets.map((ds, idx) => {
      const L = ds.L;
      const color = SIZE_COLORS[idx % SIZE_COLORS.length];
      if (viewMode === 'binder') {
        return {
          label: `L=${L}`,
          x: ds.points.map((p) => p.T),
          y: ds.points.map((p) => p.U4),
          color,
          showPoints: true,
        };
      }
      if (viewMode === 'collapseM') {
        const scaleX = Math.pow(L, invNu);
        const scaleM = Math.pow(L, betaNu);
        return {
          label: `L=${L}`,
          x: ds.points.map((p) => ((p.T - collapseTc) / collapseTc) * scaleX),
          y: ds.points.map((p) => p.absM * scaleM),
          color,
          showPoints: true,
        };
      }
      // collapseChi
      const scaleX = Math.pow(L, invNu);
      const scaleChi = Math.pow(L, -gammaNu);
      return {
        label: `L=${L}`,
        x: ds.points.map((p) => ((p.T - collapseTc) / collapseTc) * scaleX),
        y: ds.points.map((p) => p.chi * scaleChi),
        color,
        showPoints: true,
      };
    });
  }, [activeDatasets, viewMode, collapseTc, betaNu, gammaNu, invNu]);

  const resetExact2DExponents = () => {
    setCollapseTc(Number(exactTc.toFixed(4)));
    setBetaNu(0.125);
    setGammaNu(1.75);
    setInvNu(1.0);
  };

  return (
    <FloatingWindow
      id="fss"
      subtitle={`Tc*≈${(fssEst.estimatedTc || exactTc).toFixed(3)} | Collapse σ=${dispersion.toFixed(3)}`}
    >
      {/* Top Mode & Data Source Bar */}
      <div
        style={{
          display: 'flex',
          justifyContent: 'space-between',
          alignItems: 'center',
          gap: 6,
          flexWrap: 'wrap',
        }}
      >
        <div
          style={{
            display: 'flex',
            background: 'rgba(15, 23, 42, 0.8)',
            padding: 3,
            borderRadius: 7,
            border: '1px solid rgba(148, 163, 184, 0.16)',
          }}
        >
          <button
            onClick={() => setViewMode('collapseM')}
            style={{
              border: 'none',
              padding: '4px 8px',
              borderRadius: 5,
              fontSize: 10.5,
              fontWeight: 600,
              cursor: 'pointer',
              background: viewMode === 'collapseM' ? '#0284c7' : 'transparent',
              color: viewMode === 'collapseM' ? '#fff' : '#94a3b8',
            }}
          >
            |m| L^(β/ν) Collapse
          </button>
          <button
            onClick={() => setViewMode('collapseChi')}
            style={{
              border: 'none',
              padding: '4px 8px',
              borderRadius: 5,
              fontSize: 10.5,
              fontWeight: 600,
              cursor: 'pointer',
              background:
                viewMode === 'collapseChi' ? '#0284c7' : 'transparent',
              color: viewMode === 'collapseChi' ? '#fff' : '#94a3b8',
            }}
          >
            χ L^(-γ/ν) Collapse
          </button>
          <button
            onClick={() => setViewMode('binder')}
            style={{
              border: 'none',
              padding: '4px 8px',
              borderRadius: 5,
              fontSize: 10.5,
              fontWeight: 600,
              cursor: 'pointer',
              background: viewMode === 'binder' ? '#0284c7' : 'transparent',
              color: viewMode === 'binder' ? '#fff' : '#94a3b8',
            }}
          >
            Binder U₄(T) Crossing
          </button>
        </div>

        <div style={{ display: 'flex', gap: 5 }}>
          <button
            onClick={resetExact2DExponents}
            title="Snap sliders to exact 2D Ising universality class exponents (β/ν=1/8, γ/ν=7/4, 1/ν=1)"
            style={{
              padding: '3px 7px',
              borderRadius: 5,
              border: '1px solid rgba(250, 204, 21, 0.45)',
              background: 'rgba(250, 204, 21, 0.15)',
              color: '#fde047',
              fontSize: 10,
              fontWeight: 600,
              cursor: 'pointer',
            }}
          >
            2D Ising Exact
          </button>
          <button
            onClick={() =>
              isSweeping ? abortLiveSweep() : startLiveSweep([8, 16, 24, 32])
            }
            style={{
              padding: '3px 8px',
              borderRadius: 5,
              border: '1px solid rgba(74, 222, 128, 0.45)',
              background: isSweeping
                ? 'rgba(239, 68, 68, 0.25)'
                : 'rgba(34, 197, 94, 0.18)',
              color: isSweeping ? '#fca5a5' : '#4ade80',
              fontSize: 10,
              fontWeight: 600,
              cursor: 'pointer',
            }}
          >
            {isSweeping
              ? `Sweeping (${Math.round(sweepProgress * 100)}%)`
              : useLiveSweepData
              ? 'Re-run Live FSS'
              : 'Run Live Multi-L'}
          </button>
          {useLiveSweepData && (
            <button
              onClick={() => setUseLiveSweepData(false)}
              style={{
                padding: '3px 7px',
                borderRadius: 5,
                border: '1px solid rgba(56,189,248,0.4)',
                background: 'rgba(56,189,248,0.15)',
                color: '#38bdf8',
                fontSize: 10,
                cursor: 'pointer',
              }}
            >
              Preset
            </button>
          )}
        </div>
      </div>

      {/* Main FSS / Data Collapse Plot */}
      <ScientificPlot
        title={
          viewMode === 'binder'
            ? `Binder Cumulant U₄(T) = 1 - ⟨m⁴⟩/(3⟨m²⟩²) [Crossing Tc* ≈ ${(
                fssEst.estimatedTc || exactTc
              ).toFixed(3)}]`
            : viewMode === 'collapseM'
            ? `Universal Order Parameter Collapse: |m| L^(β/ν) vs ((T - Tc)/Tc) L^(1/ν)`
            : `Universal Susceptibility Collapse: χ L^(-γ/ν) vs ((T - Tc)/Tc) L^(1/ν)`
        }
        xLabel={
          viewMode === 'binder'
            ? 'Temperature T'
            : 'Rescaled Temperature x = ((T - Tc)/Tc) L^(1/ν)'
        }
        yLabel={
          viewMode === 'binder'
            ? 'Binder Cumulant U₄'
            : viewMode === 'collapseM'
            ? '|m| L^(β/ν)'
            : 'χ L^(-γ/ν)'
        }
        height={175}
        verticalMarkerX={viewMode === 'binder' ? collapseTc : 0.0}
        verticalMarkerLabel={viewMode === 'binder' ? 'Tc' : 'x=0'}
        series={plotSeries}
      />

      {/* Interactive Exponent & Critical Temperature Tuning Sliders */}
      <div
        style={{
          background: 'rgba(15, 23, 42, 0.65)',
          padding: 9,
          borderRadius: 8,
          border: '1px solid rgba(148, 163, 184, 0.14)',
          display: 'grid',
          gridTemplateColumns: '1fr 1fr',
          gap: '6px 12px',
          fontSize: 11,
        }}
      >
        <div>
          <div style={{ display: 'flex', justifyContent: 'space-between' }}>
            <span>Critical Temp Tc:</span>
            <strong style={{ fontFamily: '"JetBrains Mono", monospace', color: '#facc15' }}>
              {collapseTc.toFixed(3)}
            </strong>
          </div>
          <input
            type="range"
            min={exactTc * 0.75}
            max={exactTc * 1.25}
            step={0.005}
            value={collapseTc}
            onChange={(e) => setCollapseTc(parseFloat(e.target.value))}
            style={{ width: '100%', accentColor: '#facc15' }}
          />
        </div>

        <div>
          <div style={{ display: 'flex', justifyContent: 'space-between' }}>
            <span>1 / ν (Corr. Exponent):</span>
            <strong style={{ fontFamily: '"JetBrains Mono", monospace', color: '#38bdf8' }}>
              {invNu.toFixed(2)} (exact 1.00)
            </strong>
          </div>
          <input
            type="range"
            min={0.4}
            max={1.6}
            step={0.02}
            value={invNu}
            onChange={(e) => setInvNu(parseFloat(e.target.value))}
            style={{ width: '100%', accentColor: '#38bdf8' }}
          />
        </div>

        <div>
          <div style={{ display: 'flex', justifyContent: 'space-between' }}>
            <span>β / ν (Order Exp.):</span>
            <strong style={{ fontFamily: '"JetBrains Mono", monospace', color: '#22d3ee' }}>
              {betaNu.toFixed(3)} (exact 0.125)
            </strong>
          </div>
          <input
            type="range"
            min={0.0}
            max={0.5}
            step={0.005}
            value={betaNu}
            onChange={(e) => setBetaNu(parseFloat(e.target.value))}
            style={{ width: '100%', accentColor: '#22d3ee' }}
          />
        </div>

        <div>
          <div style={{ display: 'flex', justifyContent: 'space-between' }}>
            <span>γ / ν (Susc. Exp.):</span>
            <strong style={{ fontFamily: '"JetBrains Mono", monospace', color: '#4ade80' }}>
              {gammaNu.toFixed(2)} (exact 1.75)
            </strong>
          </div>
          <input
            type="range"
            min={0.8}
            max={2.4}
            step={0.02}
            value={gammaNu}
            onChange={(e) => setGammaNu(parseFloat(e.target.value))}
            style={{ width: '100%', accentColor: '#4ade80' }}
          />
        </div>
      </div>
    </FloatingWindow>
  );
};
