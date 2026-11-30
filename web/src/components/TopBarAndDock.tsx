// ============================================================================
// Top Telemetry Bar & Bottom Glassmorphic Launcher Dock (`TopBarAndDock.tsx`)
// ============================================================================

import {
  Activity,
  Cpu,
  Eye,
  EyeOff,
  Flame,
  GitBranch,
  Grid,
  Layers,
  LayoutGrid,
  Pause,
  Play,
  Sliders,
  Sparkles,
  StepForward,
  TrendingUp,
} from 'lucide-react';
import React from 'react';
import { ColorMode, EXACT_TC } from '../engine/types';
import { useSimulation, WindowId } from '../store/simulationStore';

export const TopTelemetryBar: React.FC = () => {
  const {
    params,
    running,
    setRunning,
    stepOnce,
    snapToTc,
    colorMode,
    setColorMode,
    fps,
    latestFrame,
    latestAnalysis,
    zenMode,
    setZenMode,
  } = useSimulation();

  const tc = EXACT_TC[params.lattice] * Math.abs(params.J || 1.0);
  const ratio = tc > 0 ? params.T / tc : 99;

  let regimeLabel = 'CRITICAL POINT (T ≈ Tc)';
  let regimeColor = '#facc15';
  if (params.J < 0 && (params.lattice === 'Triangular' || params.lattice === 'Kagome')) {
    regimeLabel = 'FRUSTRATED ANTIFERROMAGNET (J < 0)';
    regimeColor = '#f43f5e';
  } else if (ratio < 0.94) {
    regimeLabel = 'FERROMAGNETIC ORDERED (T < Tc)';
    regimeColor = '#22d3ee';
  } else if (ratio > 1.06) {
    regimeLabel = 'PARAMAGNETIC DISORDERED (T > Tc)';
    regimeColor = '#a855f7';
  }

  const colorModes: { id: ColorMode; label: string }[] = [
    { id: 'spin', label: 'Spin ±1' },
    { id: 'cluster', label: 'Clusters' },
    { id: 'energy', label: 'Local Energy' },
    { id: 'activity', label: 'Flip Activity' },
  ];

  return (
    <div
      style={{
        position: 'fixed',
        top: 10,
        left: 16,
        right: 16,
        height: 44,
        zIndex: 500,
        background: 'rgba(10, 15, 28, 0.84)',
        backdropFilter: 'blur(16px)',
        border: '1px solid rgba(148, 163, 184, 0.22)',
        borderRadius: 12,
        padding: '0 14px',
        display: 'flex',
        alignItems: 'center',
        justifyContent: 'space-between',
        boxShadow: '0 10px 30px rgba(0, 0, 0, 0.5)',
        fontFamily: 'Inter, sans-serif',
      }}
    >
      {/* Left: Brand & Phase Regime Pill */}
      <div style={{ display: 'flex', alignItems: 'center', gap: 12 }}>
        <div
          style={{
            display: 'flex',
            alignItems: 'center',
            gap: 7,
            fontWeight: 700,
            fontSize: 13.5,
            color: '#f8fafc',
            letterSpacing: '0.04em',
          }}
        >
          <Sparkles size={16} color="#38bdf8" />
          <span>CRITICALITY</span>
          <span
            style={{
              fontSize: 10,
              padding: '1px 6px',
              borderRadius: 4,
              background: 'rgba(56, 189, 248, 0.18)',
              color: '#38bdf8',
              fontFamily: '"JetBrains Mono", monospace',
            }}
          >
            v2.0
          </span>
        </div>

        <div
          style={{
            fontSize: 11,
            fontWeight: 600,
            padding: '3px 9px',
            borderRadius: 999,
            background: `${regimeColor}1f`,
            border: `1px solid ${regimeColor}66`,
            color: regimeColor,
            fontFamily: '"JetBrains Mono", monospace',
          }}
        >
          {regimeLabel} ({ratio.toFixed(2)} Tc)
        </div>
      </div>

      {/* Center: Live Telemetry Readouts */}
      <div
        style={{
          display: 'flex',
          alignItems: 'center',
          gap: 16,
          fontFamily: '"JetBrains Mono", monospace',
          fontSize: 11.5,
          color: '#cbd5e1',
        }}
      >
        <div>
          <span style={{ color: '#64748b' }}>T:</span>{' '}
          <strong style={{ color: '#f8fafc' }}>{params.T.toFixed(3)}</strong>
        </div>
        <div>
          <span style={{ color: '#64748b' }}>⟨e⟩:</span>{' '}
          <strong style={{ color: '#38bdf8' }}>
            {(latestFrame?.energyPerSpin ?? 0).toFixed(3)}
          </strong>
        </div>
        <div>
          <span style={{ color: '#64748b' }}>|m|:</span>{' '}
          <strong style={{ color: '#f59e0b' }}>
            {(latestFrame?.absMagPerSpin ?? 0).toFixed(3)}
          </strong>
        </div>
        <div>
          <span style={{ color: '#64748b' }}>ξ:</span>{' '}
          <strong style={{ color: '#4ade80' }}>
            {(latestAnalysis?.xi ?? 0).toFixed(2)}
          </strong>
        </div>
        <div>
          <span style={{ color: '#64748b' }}>τ_int:</span>{' '}
          <strong style={{ color: '#e879f9' }}>
            {(latestAnalysis?.tauInt ?? 0.5).toFixed(1)}
          </strong>
        </div>
        {latestFrame && latestFrame.spanningClusterId >= 0 && (
          <div
            style={{
              padding: '2px 7px',
              borderRadius: 5,
              background: 'rgba(250, 204, 21, 0.2)',
              color: '#facc15',
              fontWeight: 700,
              fontSize: 10.5,
            }}
          >
            SPANNING CLUSTER!
          </div>
        )}
      </div>

      {/* Right: Quick Color Mode Switcher & Transport Controls */}
      <div style={{ display: 'flex', alignItems: 'center', gap: 8 }}>
        <div
          style={{
            display: 'flex',
            background: 'rgba(15, 23, 42, 0.85)',
            padding: 3,
            borderRadius: 8,
            border: '1px solid rgba(148, 163, 184, 0.16)',
          }}
        >
          {colorModes.map((cm) => (
            <button
              key={cm.id}
              onClick={() => setColorMode(cm.id)}
              style={{
                border: 'none',
                padding: '4px 8px',
                borderRadius: 6,
                fontSize: 11,
                fontWeight: 600,
                cursor: 'pointer',
                background:
                  colorMode === cm.id ? '#0284c7' : 'transparent',
                color: colorMode === cm.id ? '#ffffff' : '#94a3b8',
              }}
            >
              {cm.label}
            </button>
          ))}
        </div>

        <button
          onClick={snapToTc}
          title="Snap Temperature to Exact Analytical Tc"
          style={{
            padding: '5px 9px',
            borderRadius: 7,
            border: '1px solid rgba(250, 204, 21, 0.45)',
            background: 'rgba(250, 204, 21, 0.14)',
            color: '#fde047',
            fontSize: 11,
            fontWeight: 600,
            cursor: 'pointer',
            fontFamily: '"JetBrains Mono", monospace',
          }}
        >
          T = Tc
        </button>

        <button
          onClick={() => setRunning(!running)}
          style={{
            display: 'flex',
            alignItems: 'center',
            gap: 5,
            padding: '5px 11px',
            borderRadius: 7,
            border: 'none',
            background: running ? '#ef4444' : '#10b981',
            color: '#ffffff',
            fontSize: 11.5,
            fontWeight: 600,
            cursor: 'pointer',
          }}
        >
          {running ? <Pause size={13} /> : <Play size={13} />}
          {running ? 'Pause' : 'Run'}
        </button>

        <button
          onClick={stepOnce}
          title="Single Monte Carlo Sweep"
          style={{
            padding: '5px 8px',
            borderRadius: 7,
            border: '1px solid rgba(148, 163, 184, 0.25)',
            background: 'rgba(30, 41, 59, 0.7)',
            color: '#e2e8f0',
            cursor: 'pointer',
            display: 'flex',
            alignItems: 'center',
          }}
        >
          <StepForward size={13} />
        </button>

        <button
          onClick={() => setZenMode(!zenMode)}
          title={zenMode ? 'Show Floating Windows' : 'Zen Full-Screen Canvas Mode'}
          style={{
            padding: '5px 8px',
            borderRadius: 7,
            border: '1px solid rgba(148, 163, 184, 0.25)',
            background: zenMode
              ? 'rgba(56, 189, 248, 0.28)'
              : 'rgba(30, 41, 59, 0.7)',
            color: '#e2e8f0',
            cursor: 'pointer',
            display: 'flex',
            alignItems: 'center',
          }}
        >
          {zenMode ? <Eye size={13} /> : <EyeOff size={13} />}
        </button>

        <span
          style={{
            fontSize: 10.5,
            color: '#64748b',
            fontFamily: '"JetBrains Mono", monospace',
            minWidth: 48,
            textAlign: 'right',
          }}
        >
          {fps} FPS
        </span>
      </div>
    </div>
  );
};

export const BottomDock: React.FC = () => {
  const { windows, toggleWindow, tileWindows, zenMode, setZenMode } =
    useSimulation();

  const dockItems: { id: WindowId; label: string; icon: React.ReactNode }[] = [
    { id: 'controls', label: 'Controls & Algo', icon: <Sliders size={16} /> },
    {
      id: 'thermodynamics',
      label: 'Thermodynamics',
      icon: <Flame size={16} />,
    },
    {
      id: 'correlations',
      label: 'S(q) & G(r)',
      icon: <Activity size={16} />,
    },
    {
      id: 'fss',
      label: 'FSS & Collapse',
      icon: <TrendingUp size={16} />,
    },
    {
      id: 'renormalization',
      label: 'Block-Spin RG',
      icon: <Grid size={16} />,
    },
    {
      id: 'freeEnergy',
      label: 'Free Energy & WL',
      icon: <Layers size={16} />,
    },
  ];

  return (
    <div
      style={{
        position: 'fixed',
        bottom: 14,
        left: '50%',
        transform: 'translateX(-50%)',
        zIndex: 500,
        background: 'rgba(10, 15, 28, 0.86)',
        backdropFilter: 'blur(18px)',
        border: '1px solid rgba(148, 163, 184, 0.24)',
        borderRadius: 16,
        padding: '6px 10px',
        display: 'flex',
        alignItems: 'center',
        gap: 8,
        boxShadow: '0 14px 36px rgba(0, 0, 0, 0.65)',
      }}
    >
      {dockItems.map((item) => {
        const w = windows[item.id];
        const active = w.isOpen && !w.isMinimized && !zenMode;
        return (
          <button
            key={item.id}
            onClick={() => {
              if (zenMode) setZenMode(false);
              toggleWindow(item.id);
            }}
            style={{
              display: 'flex',
              alignItems: 'center',
              gap: 7,
              padding: '7px 12px',
              borderRadius: 10,
              border: active
                ? '1px solid rgba(56, 189, 248, 0.55)'
                : '1px solid transparent',
              background: active
                ? 'rgba(14, 165, 233, 0.22)'
                : 'rgba(30, 41, 59, 0.55)',
              color: active ? '#38bdf8' : '#cbd5e1',
              fontSize: 12,
              fontWeight: 600,
              cursor: 'pointer',
              transition: 'all 0.15s ease',
            }}
          >
            {item.icon}
            <span>{item.label}</span>
            {w.isOpen && (
              <span
                style={{
                  width: 6,
                  height: 6,
                  borderRadius: '50%',
                  background: active ? '#38bdf8' : '#64748b',
                }}
              />
            )}
          </button>
        );
      })}

      <div
        style={{
          width: 1,
          height: 24,
          background: 'rgba(148, 163, 184, 0.2)',
          margin: '0 2px',
        }}
      />

      <button
        onClick={tileWindows}
        title="Tile All Open Windows Neat Grid"
        style={{
          display: 'flex',
          alignItems: 'center',
          gap: 6,
          padding: '7px 11px',
          borderRadius: 10,
          border: '1px solid rgba(148, 163, 184, 0.2)',
          background: 'rgba(30, 41, 59, 0.65)',
          color: '#e2e8f0',
          fontSize: 11.5,
          fontWeight: 600,
          cursor: 'pointer',
        }}
      >
        <LayoutGrid size={15} />
        <span>Tile</span>
      </button>
    </div>
  );
};

export { Cpu, GitBranch };
