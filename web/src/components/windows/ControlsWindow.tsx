// ============================================================================
// Window 1: Simulation Control & Live Algorithm Deck (`ControlsWindow.tsx`)
// ============================================================================

import React from 'react';
import {
  AlgorithmType,
  BoundaryType,
  ColorMode,
  EXACT_TC,
  LatticeType,
} from '../../engine/types';
import { useSimulation } from '../../store/simulationStore';
import { FloatingWindow } from '../FloatingWindow';

const LATTICES: LatticeType[] = ['Square', 'Triangular', 'Honeycomb', 'Kagome'];
const ALGORITHMS: { id: AlgorithmType; label: string; badge: string }[] = [
  { id: 'Metropolis', label: 'Metropolis-Hastings', badge: 'Local O(N)' },
  { id: 'Glauber', label: 'Glauber Dynamics', badge: 'Logistic' },
  { id: 'Checkerboard', label: 'Checkerboard Heat-Bath', badge: 'Chromatic' },
  { id: 'Wolff', label: 'Wolff Single-Cluster', badge: 'z ≈ 0.25' },
  { id: 'SwendsenWang', label: 'Swendsen-Wang Multi-Cluster', badge: 'Union-Find' },
  { id: 'ParallelTempering', label: 'Parallel Tempering (6 Replicas)', badge: 'Replica Exch' },
  { id: 'WangLandau', label: 'Wang-Landau Flat Histogram', badge: 'DOS g(E)' },
];

export const ControlsWindow: React.FC = () => {
  const {
    params,
    updateParams,
    snapToTc,
    setSpinState,
    colorMode,
    setColorMode,
    showBonds,
    setShowBonds,
    latestFrame,
  } = useSimulation();

  const exactTc = EXACT_TC[params.lattice] * Math.abs(params.J || 1.0);

  return (
    <FloatingWindow id="controls" subtitle={`${params.lattice} L=${params.L}`}>
      {/* 1. Lattice Topology & Size */}
      <div
        style={{
          background: 'rgba(15, 23, 42, 0.65)',
          padding: 10,
          borderRadius: 8,
          border: '1px solid rgba(148, 163, 184, 0.14)',
        }}
      >
        <div
          style={{
            fontSize: 10.5,
            fontWeight: 700,
            color: '#38bdf8',
            textTransform: 'uppercase',
            letterSpacing: '0.06em',
            marginBottom: 8,
          }}
        >
          1. Lattice Topology & Boundary
        </div>

        <div
          style={{
            display: 'grid',
            gridTemplateColumns: '1fr 1fr',
            gap: 5,
            marginBottom: 8,
          }}
        >
          {LATTICES.map((lat) => (
            <button
              key={lat}
              onClick={() => updateParams({ lattice: lat })}
              style={{
                padding: '6px 8px',
                borderRadius: 6,
                border:
                  params.lattice === lat
                    ? '1px solid #38bdf8'
                    : '1px solid rgba(148, 163, 184, 0.18)',
                background:
                  params.lattice === lat
                    ? 'rgba(14, 165, 233, 0.25)'
                    : 'rgba(30, 41, 59, 0.6)',
                color: params.lattice === lat ? '#f8fafc' : '#94a3b8',
                fontSize: 11.5,
                fontWeight: 600,
                cursor: 'pointer',
              }}
            >
              {lat}
            </button>
          ))}
        </div>

        <div
          style={{
            display: 'flex',
            justifyContent: 'space-between',
            alignItems: 'center',
            marginBottom: 4,
          }}
        >
          <span>Linear Size L (Unit Cells):</span>
          <strong style={{ fontFamily: '"JetBrains Mono", monospace' }}>
            L = {params.L} (N ={' '}
            {params.lattice === 'Honeycomb'
              ? 2 * params.L * params.L
              : params.lattice === 'Kagome'
              ? 3 * params.L * params.L
              : params.L * params.L}
            )
          </strong>
        </div>
        <div style={{ display: 'flex', gap: 5, marginBottom: 8 }}>
          {[16, 32, 48, 64, 96].map((sizeVal) => (
            <button
              key={sizeVal}
              onClick={() => updateParams({ L: sizeVal })}
              style={{
                flex: 1,
                padding: '4px 0',
                borderRadius: 5,
                border:
                  params.L === sizeVal
                    ? '1px solid #38bdf8'
                    : '1px solid rgba(148,163,184,0.2)',
                background:
                  params.L === sizeVal
                    ? 'rgba(56, 189, 248, 0.22)'
                    : 'rgba(15, 23, 42, 0.7)',
                color: params.L === sizeVal ? '#38bdf8' : '#cbd5e1',
                fontSize: 11,
                fontFamily: '"JetBrains Mono", monospace',
                cursor: 'pointer',
              }}
            >
              {sizeVal}
            </button>
          ))}
        </div>

        <div style={{ display: 'flex', gap: 6, alignItems: 'center' }}>
          {(['Periodic', 'Open'] as BoundaryType[]).map((bc) => (
            <button
              key={bc}
              onClick={() => updateParams({ bc })}
              style={{
                flex: 1,
                padding: '4px 8px',
                borderRadius: 6,
                border:
                  params.bc === bc
                    ? '1px solid #38bdf8'
                    : '1px solid rgba(148,163,184,0.18)',
                background:
                  params.bc === bc
                    ? 'rgba(56, 189, 248, 0.2)'
                    : 'rgba(30, 41, 59, 0.5)',
                color: params.bc === bc ? '#f8fafc' : '#94a3b8',
                fontSize: 11,
                cursor: 'pointer',
              }}
            >
              {bc} BC
            </button>
          ))}

          <label
            style={{
              display: 'flex',
              alignItems: 'center',
              gap: 4,
              fontSize: 11,
              color: '#cbd5e1',
              cursor: 'pointer',
            }}
          >
            <input
              type="checkbox"
              checked={showBonds}
              onChange={(e) => setShowBonds(e.target.checked)}
            />
            Bonds
          </label>
        </div>
      </div>

      {/* 2. Hamiltonian & Temperature Sliders */}
      <div
        style={{
          background: 'rgba(15, 23, 42, 0.65)',
          padding: 10,
          borderRadius: 8,
          border: '1px solid rgba(148, 163, 184, 0.14)',
        }}
      >
        <div
          style={{
            display: 'flex',
            justifyContent: 'space-between',
            alignItems: 'center',
            marginBottom: 6,
          }}
        >
          <span
            style={{
              fontSize: 10.5,
              fontWeight: 700,
              color: '#facc15',
              textTransform: 'uppercase',
              letterSpacing: '0.06em',
            }}
          >
            2. Hamiltonian Parameters
          </span>
          <button
            onClick={snapToTc}
            style={{
              padding: '2px 7px',
              borderRadius: 5,
              border: '1px solid rgba(250, 204, 21, 0.45)',
              background: 'rgba(250, 204, 21, 0.15)',
              color: '#fde047',
              fontSize: 10,
              fontWeight: 600,
              cursor: 'pointer',
            }}
          >
            Snap Tc = {exactTc.toFixed(3)}
          </button>
        </div>

        {/* Temperature T */}
        <div style={{ marginBottom: 8 }}>
          <div style={{ display: 'flex', justifyContent: 'space-between' }}>
            <span>Temperature T (k_B T):</span>
            <strong
              style={{
                color: '#facc15',
                fontFamily: '"JetBrains Mono", monospace',
              }}
            >
              {params.T.toFixed(4)}
            </strong>
          </div>
          <input
            type="range"
            min={0.1}
            max={5.5}
            step={0.005}
            value={params.T}
            onChange={(e) => updateParams({ T: parseFloat(e.target.value) })}
            style={{ width: '100%', accentColor: '#facc15' }}
          />
        </div>

        {/* Coupling J */}
        <div style={{ marginBottom: 8 }}>
          <div style={{ display: 'flex', justifyContent: 'space-between' }}>
            <span>Exchange Coupling J:</span>
            <strong
              style={{
                color: params.J >= 0 ? '#38bdf8' : '#f43f5e',
                fontFamily: '"JetBrains Mono", monospace',
              }}
            >
              {params.J.toFixed(2)} ({params.J >= 0 ? 'Ferro' : 'Antiferro'})
            </strong>
          </div>
          <input
            type="range"
            min={-2.0}
            max={2.0}
            step={0.05}
            value={params.J}
            onChange={(e) => updateParams({ J: parseFloat(e.target.value) })}
            style={{ width: '100%', accentColor: '#38bdf8' }}
          />
        </div>

        {/* External Field h */}
        <div>
          <div style={{ display: 'flex', justifyContent: 'space-between' }}>
            <span>External Magnetic Field h:</span>
            <strong
              style={{
                color: '#a855f7',
                fontFamily: '"JetBrains Mono", monospace',
              }}
            >
              {params.h.toFixed(2)}
            </strong>
          </div>
          <input
            type="range"
            min={-1.5}
            max={1.5}
            step={0.02}
            value={params.h}
            onChange={(e) => updateParams({ h: parseFloat(e.target.value) })}
            style={{ width: '100%', accentColor: '#a855f7' }}
          />
        </div>
      </div>

      {/* 3. Live Hot-Swappable Monte Carlo Algorithm Selector */}
      <div
        style={{
          background: 'rgba(15, 23, 42, 0.65)',
          padding: 10,
          borderRadius: 8,
          border: '1px solid rgba(148, 163, 184, 0.14)',
        }}
      >
        <div
          style={{
            fontSize: 10.5,
            fontWeight: 700,
            color: '#4ade80',
            textTransform: 'uppercase',
            letterSpacing: '0.06em',
            marginBottom: 6,
          }}
        >
          3. Monte Carlo Algorithm (Live Hot-Swap)
        </div>

        <div style={{ display: 'flex', flexDirection: 'column', gap: 4 }}>
          {ALGORITHMS.map((alg) => {
            const active = params.algo === alg.id;
            return (
              <button
                key={alg.id}
                onClick={() => updateParams({ algo: alg.id })}
                style={{
                  display: 'flex',
                  justifyContent: 'space-between',
                  alignItems: 'center',
                  padding: '5px 9px',
                  borderRadius: 6,
                  border: active
                    ? '1px solid #4ade80'
                    : '1px solid rgba(148, 163, 184, 0.15)',
                  background: active
                    ? 'rgba(34, 197, 94, 0.2)'
                    : 'rgba(30, 41, 59, 0.5)',
                  color: active ? '#f8fafc' : '#cbd5e1',
                  fontSize: 11.5,
                  fontWeight: active ? 600 : 500,
                  cursor: 'pointer',
                  textAlign: 'left',
                }}
              >
                <span>{alg.label}</span>
                <span
                  style={{
                    fontSize: 9.5,
                    padding: '1px 5px',
                    borderRadius: 4,
                    background: 'rgba(15, 23, 42, 0.7)',
                    color: active ? '#4ade80' : '#94a3b8',
                    fontFamily: '"JetBrains Mono", monospace',
                  }}
                >
                  {alg.badge}
                </span>
              </button>
            );
          })}
        </div>

        <div
          style={{
            display: 'flex',
            justifyContent: 'space-between',
            alignItems: 'center',
            marginTop: 8,
          }}
        >
          <span>Sweeps / Visual Frame:</span>
          <strong style={{ fontFamily: '"JetBrains Mono", monospace' }}>
            {params.sweepsPerFrame}×
          </strong>
        </div>
        <input
          type="range"
          min={1}
          max={12}
          step={1}
          value={params.sweepsPerFrame}
          onChange={(e) =>
            updateParams({ sweepsPerFrame: parseInt(e.target.value, 10) })
          }
          style={{ width: '100%', accentColor: '#4ade80' }}
        />
      </div>

      {/* 4. Initial State & Canvas Color Layer */}
      <div style={{ display: 'flex', gap: 6 }}>
        <button
          onClick={() => setSpinState('random')}
          style={{
            flex: 1,
            padding: '6px',
            borderRadius: 6,
            border: '1px solid rgba(148,163,184,0.22)',
            background: 'rgba(30, 41, 59, 0.75)',
            color: '#f8fafc',
            fontSize: 11,
            fontWeight: 600,
            cursor: 'pointer',
          }}
        >
          Randomize (T=∞)
        </button>
        <button
          onClick={() => setSpinState('up')}
          style={{
            flex: 1,
            padding: '6px',
            borderRadius: 6,
            border: '1px solid rgba(56,189,248,0.3)',
            background: 'rgba(14, 165, 233, 0.18)',
            color: '#38bdf8',
            fontSize: 11,
            fontWeight: 600,
            cursor: 'pointer',
          }}
        >
          All Up (+1)
        </button>
        <button
          onClick={() => setSpinState('down')}
          style={{
            flex: 1,
            padding: '6px',
            borderRadius: 6,
            border: '1px solid rgba(244,63,94,0.3)',
            background: 'rgba(244, 63, 94, 0.18)',
            color: '#fda4af',
            fontSize: 11,
            fontWeight: 600,
            cursor: 'pointer',
          }}
        >
          All Down (-1)
        </button>
      </div>

      <div
        style={{
          fontSize: 10.5,
          color: '#94a3b8',
          fontFamily: '"JetBrains Mono", monospace',
          display: 'flex',
          justifyContent: 'space-between',
        }}
      >
        <span>Clusters: {latestFrame?.numClusters ?? 0}</span>
        <span>Max |C|: {latestFrame?.maxClusterSize ?? 0}</span>
        <span
          style={{ cursor: 'pointer', color: '#38bdf8' }}
          onClick={() =>
            setColorMode(colorMode === 'cluster' ? 'spin' : 'cluster')
          }
        >
          [{colorMode.toUpperCase()}]
        </span>
      </div>
    </FloatingWindow>
  );
};
