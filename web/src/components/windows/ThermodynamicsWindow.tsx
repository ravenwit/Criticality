// ============================================================================
// Window 2: Thermodynamics & Phase Transition Curves (`ThermodynamicsWindow.tsx`)
// ============================================================================

import React, { useState } from 'react';
import { EXACT_TC } from '../../engine/types';
import { useSimulation } from '../../store/simulationStore';
import { FloatingWindow } from '../FloatingWindow';
import { ScientificPlot } from '../ScientificPlot';

export const ThermodynamicsWindow: React.FC = () => {
  const {
    params,
    history,
    latestFrame,
    presetDatasets,
    liveSweepDatasets,
    useLiveSweepData,
    setUseLiveSweepData,
    isSweeping,
    sweepProgress,
    startLiveSweep,
    abortLiveSweep,
  } = useSimulation();

  const [tab, setTab] = useState<'live' | 'sweep'>('live');
  const tc = EXACT_TC[params.lattice] * Math.abs(params.J || 1.0);

  const activeDatasets =
    useLiveSweepData && liveSweepDatasets.length > 0
      ? liveSweepDatasets
      : presetDatasets[params.lattice] || [];

  // Pick largest L curve for single-curve thermodynamic display, or show L=32/64
  const primarySweep =
    activeDatasets.length > 0
      ? activeDatasets[activeDatasets.length - 1]
      : null;

  return (
    <FloatingWindow
      id="thermodynamics"
      subtitle={`Cv=${(latestFrame?.specificHeat ?? 0).toFixed(2)} χ=${(
        latestFrame?.susceptibility ?? 0
      ).toFixed(2)}`}
    >
      {/* Top Tab Switcher */}
      <div
        style={{
          display: 'flex',
          justifyContent: 'space-between',
          alignItems: 'center',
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
            onClick={() => setTab('live')}
            style={{
              border: 'none',
              padding: '4px 10px',
              borderRadius: 5,
              fontSize: 11,
              fontWeight: 600,
              cursor: 'pointer',
              background: tab === 'live' ? '#0284c7' : 'transparent',
              color: tab === 'live' ? '#fff' : '#94a3b8',
            }}
          >
            Live Time-Series
          </button>
          <button
            onClick={() => setTab('sweep')}
            style={{
              border: 'none',
              padding: '4px 10px',
              borderRadius: 5,
              fontSize: 11,
              fontWeight: 600,
              cursor: 'pointer',
              background: tab === 'sweep' ? '#0284c7' : 'transparent',
              color: tab === 'sweep' ? '#fff' : '#94a3b8',
            }}
          >
            Phase Transition Curves vs T
          </button>
        </div>

        <div
          style={{
            fontFamily: '"JetBrains Mono", monospace',
            fontSize: 11,
            color: '#facc15',
          }}
        >
          U₄ = {(latestFrame?.binderU4 ?? 0).toFixed(3)}
        </div>
      </div>

      {tab === 'live' ? (
        <>
          <ScientificPlot
            title="Internal Energy per Spin e(t) = E / N"
            xLabel="Monte Carlo Sweep Step"
            yLabel="e = E / N"
            height={132}
            series={[
              {
                label: 'e(t)',
                x: history.steps,
                y: history.energies,
                color: '#38bdf8',
              },
            ]}
          />
          <ScientificPlot
            title="Order Parameter m(t) & |m|(t)"
            xLabel="Monte Carlo Sweep Step"
            yLabel="Magnetization"
            height={132}
            yMinOverride={-1.05}
            yMaxOverride={1.05}
            series={[
              {
                label: 'm(t)',
                x: history.steps,
                y: history.mags,
                color: '#f59e0b',
              },
              {
                label: '|m|(t)',
                x: history.steps,
                y: history.absMags,
                color: '#22d3ee',
                dashed: true,
              },
            ]}
          />
        </>
      ) : (
        <>
          <div
            style={{
              display: 'flex',
              justifyContent: 'space-between',
              alignItems: 'center',
              gap: 6,
            }}
          >
            <div style={{ display: 'flex', gap: 5 }}>
              <button
                onClick={() => setUseLiveSweepData(false)}
                style={{
                  padding: '3px 8px',
                  borderRadius: 5,
                  border: !useLiveSweepData
                    ? '1px solid #38bdf8'
                    : '1px solid rgba(148,163,184,0.2)',
                  background: !useLiveSweepData
                    ? 'rgba(56, 189, 248, 0.2)'
                    : 'transparent',
                  color: '#e2e8f0',
                  fontSize: 10.5,
                  cursor: 'pointer',
                }}
              >
                Julia Reference Preset
              </button>
              <button
                onClick={() =>
                  isSweeping ? abortLiveSweep() : startLiveSweep([16, 32])
                }
                style={{
                  padding: '3px 8px',
                  borderRadius: 5,
                  border: '1px solid rgba(74, 222, 128, 0.45)',
                  background: isSweeping
                    ? 'rgba(239, 68, 68, 0.25)'
                    : 'rgba(34, 197, 94, 0.2)',
                  color: isSweeping ? '#fca5a5' : '#4ade80',
                  fontSize: 10.5,
                  fontWeight: 600,
                  cursor: 'pointer',
                }}
              >
                {isSweeping
                  ? `Stop Sweep (${Math.round(sweepProgress * 100)}%)`
                  : 'Run Live Worker Sweep'}
              </button>
            </div>
          </div>

          {primarySweep ? (
            <>
              <ScientificPlot
                title={`Order Parameter ⟨|m|⟩(T) & Energy ⟨e⟩(T) [L=${primarySweep.L}]`}
                xLabel="Temperature T"
                yLabel="⟨|m|⟩ , ⟨e⟩"
                height={128}
                verticalMarkerX={tc}
                verticalMarkerLabel="Tc"
                series={[
                  {
                    label: '⟨|m|⟩',
                    x: primarySweep.points.map((p) => p.T),
                    y: primarySweep.points.map((p) => p.absM),
                    color: '#22d3ee',
                    showPoints: true,
                  },
                  {
                    label: '⟨e⟩',
                    x: primarySweep.points.map((p) => p.T),
                    y: primarySweep.points.map((p) => p.E),
                    color: '#a855f7',
                  },
                ]}
              />
              <ScientificPlot
                title={`Specific Heat Cv(T) & Susceptibility χ(T) [L=${primarySweep.L}]`}
                xLabel="Temperature T"
                yLabel="Cv , χ"
                height={128}
                verticalMarkerX={tc}
                verticalMarkerLabel="Tc"
                series={[
                  {
                    label: 'Cv(T)',
                    x: primarySweep.points.map((p) => p.T),
                    y: primarySweep.points.map((p) => p.Cv),
                    color: '#f43f5e',
                    showPoints: true,
                  },
                  {
                    label: 'χ(T)/10',
                    x: primarySweep.points.map((p) => p.T),
                    y: primarySweep.points.map((p) => p.chi * 0.1),
                    color: '#4ade80',
                  },
                ]}
              />
            </>
          ) : (
            <div style={{ color: '#94a3b8', padding: 16 }}>
              Click "Run Live Worker Sweep" to compute thermodynamic curves.
            </div>
          )}
        </>
      )}
    </FloatingWindow>
  );
};
