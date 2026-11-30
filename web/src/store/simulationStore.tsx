// ============================================================================
// Main-Thread Reactive Simulation Store & Web Worker Bridge
// ============================================================================

import React, {
  createContext,
  useCallback,
  useContext,
  useEffect,
  useRef,
  useState,
} from 'react';
import {
  AlgorithmType,
  AnalysisSnapshot,
  BoundaryType,
  ColorMode,
  EXACT_TC,
  FrameTickPayload,
  LatticeType,
  SimulationParams,
  SweepDataset,
} from '../engine/types';

export type WindowId =
  | 'controls'
  | 'thermodynamics'
  | 'correlations'
  | 'fss'
  | 'renormalization'
  | 'freeEnergy';

export interface WindowState {
  id: WindowId;
  title: string;
  isOpen: boolean;
  isMinimized: boolean;
  x: number;
  y: number;
  width: number;
  height: number;
  zIndex: number;
}

export interface GeometryBuffers {
  lattice: LatticeType;
  L: number;
  N: number;
  Tc: number;
  coordsX: Float32Array;
  coordsY: Float32Array;
  bondSegments: Float32Array;
  bondPairs: Int32Array;
}

export interface TimeSeriesBuffer {
  steps: number[];
  energies: number[];
  mags: number[];
  absMags: number[];
}

interface SimulationContextValue {
  params: SimulationParams;
  running: boolean;
  colorMode: ColorMode;
  showBonds: boolean;
  fps: number;
  geometry: GeometryBuffers | null;
  latestFrame: FrameTickPayload | null;
  latestAnalysis: AnalysisSnapshot | null;
  history: TimeSeriesBuffer;

  // Sweep & FSS state
  presetDatasets: Record<LatticeType, SweepDataset[]>;
  liveSweepDatasets: SweepDataset[];
  useLiveSweepData: boolean;
  isSweeping: boolean;
  sweepProgress: number;

  // Window manager state
  windows: Record<WindowId, WindowState>;
  zenMode: boolean;

  // Actions
  updateParams: (partial: Partial<SimulationParams>) => void;
  setRunning: (run: boolean) => void;
  stepOnce: () => void;
  setSpinState: (mode: 'random' | 'up' | 'down') => void;
  snapToTc: () => void;
  setColorMode: (mode: ColorMode) => void;
  setShowBonds: (show: boolean) => void;
  startLiveSweep: (sizes?: number[]) => void;
  abortLiveSweep: () => void;
  setUseLiveSweepData: (useLive: boolean) => void;

  // Window actions
  toggleWindow: (id: WindowId) => void;
  focusWindow: (id: WindowId) => void;
  moveWindow: (id: WindowId, x: number, y: number) => void;
  resizeWindow: (id: WindowId, width: number, height: number) => void;
  minimizeWindow: (id: WindowId) => void;
  tileWindows: () => void;
  setZenMode: (zen: boolean) => void;
}

function buildInitialWindows(): Record<WindowId, WindowState> {
  const vw = typeof window !== 'undefined' ? window.innerWidth : 1440;
  const rightX = Math.max(360, vw - 436);

  return {
    controls: {
      id: 'controls',
      title: 'Simulation & Algorithm Deck',
      isOpen: true,
      isMinimized: false,
      x: 16,
      y: 64,
      width: 325,
      height: 550,
      zIndex: 10,
    },
    thermodynamics: {
      id: 'thermodynamics',
      title: 'Thermodynamics & Phase Curves',
      isOpen: true,
      isMinimized: false,
      x: rightX,
      y: 64,
      width: 420,
      height: 365,
      zIndex: 11,
    },
    correlations: {
      id: 'correlations',
      title: 'Structure Factor S(q) & G(r)',
      isOpen: false,
      isMinimized: false,
      x: Math.max(360, rightX - 40),
      y: 90,
      width: 460,
      height: 390,
      zIndex: 12,
    },
    fss: {
      id: 'fss',
      title: 'Finite-Size Scaling & Data Collapse',
      isOpen: false,
      isMinimized: false,
      x: 360,
      y: 120,
      width: 500,
      height: 410,
      zIndex: 13,
    },
    renormalization: {
      id: 'renormalization',
      title: 'Block-Spin Renormalization Group (RG)',
      isOpen: false,
      isMinimized: false,
      x: rightX,
      y: 440,
      width: 420,
      height: 380,
      zIndex: 14,
    },
    freeEnergy: {
      id: 'freeEnergy',
      title: 'Free Energy F(m) & Wang-Landau g(E)',
      isOpen: false,
      isMinimized: false,
      x: 380,
      y: 140,
      width: 450,
      height: 380,
      zIndex: 15,
    },
  };
}

const SimulationContext = createContext<SimulationContextValue | null>(null);

export const SimulationProvider: React.FC<{ children: React.ReactNode }> = ({
  children,
}) => {
  const [params, setParams] = useState<SimulationParams>({
    lattice: 'Square',
    L: 48,
    bc: 'Periodic',
    T: Number(EXACT_TC.Square.toFixed(4)),
    J: 1.0,
    h: 0.0,
    algo: 'Metropolis',
    sweepsPerFrame: 2,
    fkClusters: true,
  });

  const [running, setRunningState] = useState<boolean>(true);
  const [colorMode, setColorMode] = useState<ColorMode>('spin');
  const [showBonds, setShowBonds] = useState<boolean>(false);
  const [fps, setFps] = useState<number>(60);
  const [geometry, setGeometry] = useState<GeometryBuffers | null>(null);
  const [latestFrame, setLatestFrame] = useState<FrameTickPayload | null>(null);
  const [latestAnalysis, setLatestAnalysis] =
    useState<AnalysisSnapshot | null>(null);
  const [history, setHistory] = useState<TimeSeriesBuffer>({
    steps: [],
    energies: [],
    mags: [],
    absMags: [],
  });

  const [presetDatasets, setPresetDatasets] = useState<
    Record<LatticeType, SweepDataset[]>
  >({
    Square: [],
    Triangular: [],
    Honeycomb: [],
    Kagome: [],
  });
  const [liveSweepDatasets, setLiveSweepDatasets] = useState<SweepDataset[]>(
    []
  );
  const [useLiveSweepData, setUseLiveSweepData] = useState<boolean>(false);
  const [isSweeping, setIsSweeping] = useState<boolean>(false);
  const [sweepProgress, setSweepProgress] = useState<number>(0);

  const [windows, setWindows] = useState<Record<WindowId, WindowState>>(() =>
    buildInitialWindows()
  );
  const [zenMode, setZenMode] = useState<boolean>(false);
  const topZRef = useRef<number>(20);

  const simWorkerRef = useRef<Worker | null>(null);
  const sweepWorkerRef = useRef<Worker | null>(null);
  const ackRafRef = useRef<number | null>(null);
  const frameCountRef = useRef<number>(0);
  const lastFpsTimeRef = useRef<number>(performance.now());

  // Load pre-computed high-precision Julia presets from public/data/presets/presets.json
  useEffect(() => {
    fetch('./data/presets/presets.json')
      .then((res) => (res.ok ? res.json() : null))
      .then((data) => {
        if (data) {
          setPresetDatasets(data);
        }
      })
      .catch(() => {
        // Fallback if presets not yet loaded
      });
  }, []);

  // Initialize Workers
  useEffect(() => {
    const simWorker = new Worker(
      new URL('../engine/simulation.worker.ts', import.meta.url),
      { type: 'module' }
    );
    const sweepWorker = new Worker(
      new URL('../engine/sweep.worker.ts', import.meta.url),
      { type: 'module' }
    );

    simWorkerRef.current = simWorker;
    sweepWorkerRef.current = sweepWorker;

    simWorker.onmessage = (e: MessageEvent) => {
      const { type, payload } = e.data;
      if (type === 'GEOMETRY_READY') {
        setGeometry(payload);
        setHistory({ steps: [], energies: [], mags: [], absMags: [] });
      } else if (type === 'FRAME_TICK') {
        const frame: FrameTickPayload = payload;
        setLatestFrame(frame);
        if (frame.analysis) {
          setLatestAnalysis(frame.analysis);
        }
        setHistory((prev) => {
          const maxLen = 240;
          const nextLen = prev.steps.length;
          const steps =
            nextLen >= maxLen
              ? [...prev.steps.slice(1), frame.step]
              : [...prev.steps, frame.step];
          const energies =
            nextLen >= maxLen
              ? [...prev.energies.slice(1), frame.energyPerSpin]
              : [...prev.energies, frame.energyPerSpin];
          const mags =
            nextLen >= maxLen
              ? [...prev.mags.slice(1), frame.magPerSpin]
              : [...prev.mags, frame.magPerSpin];
          const absMags =
            nextLen >= maxLen
              ? [...prev.absMags.slice(1), frame.absMagPerSpin]
              : [...prev.absMags, frame.absMagPerSpin];
          return { steps, energies, mags, absMags };
        });

        frameCountRef.current++;
        const now = performance.now();
        if (now - lastFpsTimeRef.current >= 500) {
          setFps(
            Math.round(
              (frameCountRef.current * 1000) / (now - lastFpsTimeRef.current)
            )
          );
          frameCountRef.current = 0;
          lastFpsTimeRef.current = now;
        }

        // Send a single ACK_FRAME on next animation frame for smooth 60 FPS backpressure control
        if (ackRafRef.current !== null) {
          cancelAnimationFrame(ackRafRef.current);
        }
        ackRafRef.current = requestAnimationFrame(() => {
          ackRafRef.current = null;
          simWorker.postMessage({ type: 'ACK_FRAME' });
        });
      }
    };

    sweepWorker.onmessage = (e: MessageEvent) => {
      const { type, payload } = e.data;
      if (type === 'SWEEP_PROGRESS') {
        setSweepProgress(payload.progress);
        setLiveSweepDatasets((prev) => {
          const filtered = prev.filter(
            (d) => !(d.lattice === payload.lattice && d.L === payload.L)
          );
          return [
            ...filtered,
            {
              lattice: payload.lattice,
              L: payload.L,
              Tc: payload.Tc,
              points: payload.points,
            },
          ].sort((a, b) => a.L - b.L);
        });
      } else if (type === 'SWEEP_COMPLETE') {
        setIsSweeping(false);
        setSweepProgress(1.0);
      }
    };

    simWorker.postMessage({ type: 'INIT', payload: params });
    simWorker.postMessage({ type: 'START' });

    return () => {
      if (ackRafRef.current !== null) {
        cancelAnimationFrame(ackRafRef.current);
      }
      simWorker.terminate();
      sweepWorker.terminate();
    };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  const updateParams = useCallback((partial: Partial<SimulationParams>) => {
    setParams((prev) => {
      const next = { ...prev, ...partial };
      // If user switches to Honeycomb or Kagome, automatically enable bond lines for visual clarity
      if (partial.lattice && partial.lattice !== prev.lattice) {
        const nextTc = Number(
          (EXACT_TC[partial.lattice] * Math.abs(next.J || 1.0)).toFixed(4)
        );
        next.T = nextTc;
        partial = { ...partial, T: nextTc };
        setShowBonds(
          partial.lattice === 'Honeycomb' || partial.lattice === 'Kagome'
        );
      }
      simWorkerRef.current?.postMessage({
        type: 'UPDATE_PARAMS',
        payload: partial,
      });
      return next;
    });
  }, []);

  const setRunning = useCallback((run: boolean) => {
    setRunningState(run);
    simWorkerRef.current?.postMessage({ type: run ? 'START' : 'STOP' });
  }, []);

  const stepOnce = useCallback(() => {
    setRunningState(false);
    simWorkerRef.current?.postMessage({ type: 'STEP_ONCE' });
  }, []);

  const setSpinState = useCallback((mode: 'random' | 'up' | 'down') => {
    setHistory({ steps: [], energies: [], mags: [], absMags: [] });
    simWorkerRef.current?.postMessage({
      type: 'SET_SPIN_STATE',
      payload: { mode },
    });
  }, []);

  const snapToTc = useCallback(() => {
    const tc = Number(
      (EXACT_TC[params.lattice] * Math.abs(params.J || 1.0)).toFixed(4)
    );
    updateParams({ T: tc });
  }, [params.lattice, params.J, updateParams]);

  const startLiveSweep = useCallback(
    (sizes: number[] = [8, 16, 24, 32]) => {
      if (!sweepWorkerRef.current) return;
      setIsSweeping(true);
      setSweepProgress(0);
      setUseLiveSweepData(true);
      setLiveSweepDatasets([]);

      const tc = EXACT_TC[params.lattice] * Math.abs(params.J || 1.0);
      sweepWorkerRef.current.postMessage({
        type: 'RUN_SWEEP',
        payload: {
          lattice: params.lattice,
          sizes,
          bc: params.bc,
          J: params.J,
          h: params.h,
          algo: params.J > 0 && params.h === 0 ? 'Wolff' : 'Metropolis',
          tMin: Math.max(0.5, tc * 0.55),
          tMax: tc * 1.45,
          nPoints: 24,
          nTherm: 180,
          nMeasure: 240,
        },
      });
    },
    [params.lattice, params.bc, params.J, params.h]
  );

  const abortLiveSweep = useCallback(() => {
    sweepWorkerRef.current?.postMessage({ type: 'ABORT_SWEEP' });
    setIsSweeping(false);
  }, []);

  // Window Management Actions
  const focusWindow = useCallback((id: WindowId) => {
    topZRef.current += 1;
    const z = topZRef.current;
    setWindows((prev) => ({
      ...prev,
      [id]: { ...prev[id], zIndex: z, isMinimized: false },
    }));
  }, []);

  const toggleWindow = useCallback((id: WindowId) => {
    topZRef.current += 1;
    const z = topZRef.current;
    setWindows((prev) => {
      const w = prev[id];
      const nextOpen = !w.isOpen || w.isMinimized;
      return {
        ...prev,
        [id]: {
          ...w,
          isOpen: nextOpen,
          isMinimized: false,
          zIndex: z,
        },
      };
    });
  }, []);

  const moveWindow = useCallback((id: WindowId, x: number, y: number) => {
    setWindows((prev) => ({
      ...prev,
      [id]: {
        ...prev[id],
        x: Math.max(4, Math.min(window.innerWidth - 120, x)),
        y: Math.max(48, Math.min(window.innerHeight - 80, y)),
      },
    }));
  }, []);

  const resizeWindow = useCallback(
    (id: WindowId, width: number, height: number) => {
      setWindows((prev) => ({
        ...prev,
        [id]: {
          ...prev[id],
          width: Math.max(300, width),
          height: Math.max(240, height),
        },
      }));
    },
    []
  );

  const minimizeWindow = useCallback((id: WindowId) => {
    setWindows((prev) => ({
      ...prev,
      [id]: { ...prev[id], isMinimized: !prev[id].isMinimized },
    }));
  }, []);

  const tileWindows = useCallback(() => {
    setZenMode(false);
    setWindows((prev) => {
      const openIds = (Object.keys(prev) as WindowId[]).filter(
        (id) => prev[id].isOpen
      );
      if (openIds.length === 0) return prev;
      const next = { ...prev };
      const cols = Math.min(3, openIds.length);
      const pad = 14;
      const availW = window.innerWidth - pad * (cols + 1);
      const colW = Math.max(320, Math.floor(availW / cols));

      openIds.forEach((id, idx) => {
        const c = idx % cols;
        const r = Math.floor(idx / cols);
        topZRef.current++;
        next[id] = {
          ...next[id],
          isMinimized: false,
          x: pad + c * (colW + pad),
          y: 58 + r * 405,
          width: colW,
          height: 390,
          zIndex: topZRef.current,
        };
      });
      return next;
    });
  }, []);

  return (
    <SimulationContext.Provider
      value={{
        params,
        running,
        colorMode,
        showBonds,
        fps,
        geometry,
        latestFrame,
        latestAnalysis,
        history,
        presetDatasets,
        liveSweepDatasets,
        useLiveSweepData,
        isSweeping,
        sweepProgress,
        windows,
        zenMode,
        updateParams,
        setRunning,
        stepOnce,
        setSpinState,
        snapToTc,
        setColorMode,
        setShowBonds,
        startLiveSweep,
        abortLiveSweep,
        setUseLiveSweepData,
        toggleWindow,
        focusWindow,
        moveWindow,
        resizeWindow,
        minimizeWindow,
        tileWindows,
        setZenMode,
      }}
    >
      {children}
    </SimulationContext.Provider>
  );
};

export function useSimulation(): SimulationContextValue {
  const ctx = useContext(SimulationContext);
  if (!ctx) {
    throw new Error('useSimulation must be used inside SimulationProvider');
  }
  return ctx;
}

export type { AlgorithmType, BoundaryType, LatticeType };
