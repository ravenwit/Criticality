// ============================================================================
// Window 6: Landau Free Energy Landscape F(m) = -k_B T ln P(m) &
//           Wang-Landau Flat-Histogram Density of States g(E) (`FreeEnergyWindow.tsx`)
// ============================================================================

import React, { useState } from 'react';
import { useSimulation } from '../../store/simulationStore';
import { FloatingWindow } from '../FloatingWindow';
import { ScientificPlot } from '../ScientificPlot';

export const FreeEnergyWindow: React.FC = () => {
  const { latestAnalysis, params, updateParams } = useSimulation();
  const [tab, setTab] = useState<'landau' | 'wangLandau'>('landau');

  const magBins = latestAnalysis?.magBins ?? [-1, 0, 1];
  const probM = latestAnalysis?.probM ?? [0, 1, 0];
  const freeEnergyM = latestAnalysis?.freeEnergyM ?? [1, 0, 1];
  const wl = latestAnalysis?.wangLandau;

  return (
    <FloatingWindow
      id="freeEnergy"
      subtitle={
        wl ? `WL ln(f)=${wl.lnF.toExponential(1)}` : 'Spontaneous Z₂ Symmetry Breaking'
      }
    >
      {/* Top Mode Switcher */}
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
            onClick={() => setTab('landau')}
            style={{
              border: 'none',
              padding: '4px 10px',
              borderRadius: 5,
              fontSize: 11,
              fontWeight: 600,
              cursor: 'pointer',
              background: tab === 'landau' ? '#0284c7' : 'transparent',
              color: tab === 'landau' ? '#fff' : '#94a3b8',
            }}
          >
            Landau F(m) & P(m)
          </button>
          <button
            onClick={() => setTab('wangLandau')}
            style={{
              border: 'none',
              padding: '4px 10px',
              borderRadius: 5,
              fontSize: 11,
              fontWeight: 600,
              cursor: 'pointer',
              background: tab === 'wangLandau' ? '#0284c7' : 'transparent',
              color: tab === 'wangLandau' ? '#fff' : '#94a3b8',
            }}
          >
            Wang-Landau DOS ln g(E)
          </button>
        </div>

        {tab === 'wangLandau' && params.algo !== 'WangLandau' && (
          <button
            onClick={() => updateParams({ algo: 'WangLandau' })}
            style={{
              padding: '3px 8px',
              borderRadius: 5,
              border: '1px solid rgba(74, 222, 128, 0.45)',
              background: 'rgba(34, 197, 94, 0.2)',
              color: '#4ade80',
              fontSize: 10.5,
              fontWeight: 600,
              cursor: 'pointer',
            }}
          >
            Activate Wang-Landau
          </button>
        )}
      </div>

      {tab === 'landau' ? (
        <>
          <ScientificPlot
            title="Effective Landau Free Energy F(m) / k_B T = -ln P(m)"
            xLabel="Magnetization Order Parameter m"
            yLabel="ΔF(m) / k_B T"
            height={145}
            series={[
              {
                label: 'F(m)',
                x: magBins,
                y: freeEnergyM,
                color: '#facc15',
                showPoints: true,
              },
            ]}
          />
          <ScientificPlot
            title="Order Parameter Probability Distribution P(m)"
            xLabel="Magnetization Order Parameter m"
            yLabel="Probability Density P(m)"
            height={135}
            yMinOverride={0}
            series={[
              {
                label: 'P(m)',
                x: magBins,
                y: probM,
                color: '#38bdf8',
              },
            ]}
          />
        </>
      ) : wl ? (
        <>
          <ScientificPlot
            title={`Log Density of States ln g(e) [Sweeps=${wl.sweeps}, ln f=${wl.lnF.toExponential(
              1
            )}]`}
            xLabel="Energy per Spin e = E / N"
            yLabel="ln g(e) - ln g_min"
            height={142}
            series={[
              {
                label: 'ln g(e)',
                x: wl.energies,
                y: wl.lnG,
                color: '#4ade80',
              },
            ]}
          />
          <ScientificPlot
            title="Canonical Reweighted Specific Heat Cv(T) & Free Energy F(T) from g(E)"
            xLabel="Temperature T"
            yLabel="Cv(T) , F(T)"
            height={138}
            series={[
              {
                label: 'Cv(T)',
                x: wl.reweightedT,
                y: wl.reweightedCv,
                color: '#f43f5e',
              },
              {
                label: 'F(T)',
                x: wl.reweightedT,
                y: wl.reweightedF,
                color: '#22d3ee',
                dashed: true,
              },
            ]}
          />
        </>
      ) : (
        <div
          style={{
            padding: 16,
            background: 'rgba(15, 23, 42, 0.65)',
            borderRadius: 8,
            color: '#cbd5e1',
            lineHeight: 1.5,
          }}
        >
          Click <strong>Activate Wang-Landau</strong> above (or select{' '}
          <code>Wang-Landau Flat Histogram</code> in the Algorithm Deck) to
          perform flat-histogram random walks in energy space and reconstruct
          the microcanonical density of states <code>ln g(E)</code> across all
          temperatures simultaneously!
        </div>
      )}
    </FloatingWindow>
  );
};
