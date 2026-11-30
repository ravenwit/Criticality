// ============================================================================
// Criticality v2 — Root Application Layout (`App.tsx`)
// Full-screen interactive 2D geometric lattice background + Top Telemetry HUD
// + 6 Draggable/Resizable Glassmorphic Windows + Bottom Launcher Dock
// ============================================================================

import React from 'react';
import { LatticeCanvas } from './components/LatticeCanvas';
import { BottomDock, TopTelemetryBar } from './components/TopBarAndDock';
import { ControlsWindow } from './components/windows/ControlsWindow';
import { CorrelationsWindow } from './components/windows/CorrelationsWindow';
import { FreeEnergyWindow } from './components/windows/FreeEnergyWindow';
import { FSSCollapseWindow } from './components/windows/FSSCollapseWindow';
import { RenormalizationWindow } from './components/windows/RenormalizationWindow';
import { ThermodynamicsWindow } from './components/windows/ThermodynamicsWindow';
import { SimulationProvider } from './store/simulationStore';

export const App: React.FC = () => {
  return (
    <SimulationProvider>
      <div
        style={{
          width: '100vw',
          height: '100vh',
          overflow: 'hidden',
          position: 'relative',
          fontFamily: 'Inter, system-ui, -apple-system, sans-serif',
        }}
      >
        {/* Layer 0: Full-Screen Interactive 2D Geometric Lattice Canvas */}
        <LatticeCanvas />

        {/* Layer 1: Top Telemetry & Phase Regime HUD Bar */}
        <TopTelemetryBar />

        {/* Layer 2: Floating Glassmorphic Laboratory Windows */}
        <ControlsWindow />
        <ThermodynamicsWindow />
        <CorrelationsWindow />
        <FSSCollapseWindow />
        <RenormalizationWindow />
        <FreeEnergyWindow />

        {/* Layer 3: Bottom macOS / Sci-Fi Launcher Dock */}
        <BottomDock />
      </div>
    </SimulationProvider>
  );
};

export default App;
