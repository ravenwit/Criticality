// ============================================================================
// Full-Screen Interactive 2D Geometric Lattice Canvas (`LatticeCanvas.tsx`)
// Supports Square, Triangular (60° grid), Honeycomb (hexagons), and Kagome
// (corner-sharing triangles) with Pointer pan/zoom, double-click reset,
// satisfied/frustrated bond rendering, and 4 Color Modes:
//   1. Spin Orientation (±1)
//   2. Connected Cluster ID + Percolation Highlight
//   3. Local Energy & Frustration Density (e_i)
//   4. Spin-Flip Activity Heatmap
// ============================================================================

import React, { useCallback, useEffect, useRef, useState } from 'react';
import { ColorMode } from '../engine/types';
import { useSimulation } from '../store/simulationStore';

interface HoverInfo {
  siteIdx: number;
  screenX: number;
  screenY: number;
  spin: number;
  localE: number;
  clusterId: number;
  activity: number;
}

function hslToRgb(h: number, s: number, l: number): [number, number, number] {
  const c = (1 - Math.abs(2 * l - 1)) * s;
  const hp = h / 60.0;
  const x = c * (1 - Math.abs((hp % 2) - 1));
  let r1 = 0,
    g1 = 0,
    b1 = 0;
  if (hp >= 0 && hp < 1) [r1, g1, b1] = [c, x, 0];
  else if (hp >= 1 && hp < 2) [r1, g1, b1] = [x, c, 0];
  else if (hp >= 2 && hp < 3) [r1, g1, b1] = [0, c, x];
  else if (hp >= 3 && hp < 4) [r1, g1, b1] = [0, x, c];
  else if (hp >= 4 && hp < 5) [r1, g1, b1] = [x, 0, c];
  else if (hp >= 5 && hp <= 6) [r1, g1, b1] = [c, 0, x];
  const m = l - c / 2;
  return [
    Math.round((r1 + m) * 255),
    Math.round((g1 + m) * 255),
    Math.round((b1 + m) * 255),
  ];
}

const CLUSTER_PALETTE: string[] = Array.from({ length: 256 }, (_, i) => {
  const hue = (i * 137.50776405) % 360;
  const [r, g, b] = hslToRgb(hue, 0.82, 0.58);
  return `rgb(${r},${g},${b})`;
});

const CLUSTER_RGB: [number, number, number][] = Array.from(
  { length: 256 },
  (_, i) => {
    const hue = (i * 137.50776405) % 360;
    return hslToRgb(hue, 0.82, 0.58);
  }
);

function getSiteRgb(
  colorMode: ColorMode,
  spin: number,
  localE: number,
  activity: number,
  clusterId: number,
  spanningClusterId: number,
  maxClusterFraction: number,
  maxAbsE: number
): [number, number, number] {
  if (colorMode === 'spin') {
    // High-contrast Electric Cyan (+1) vs Deep Cosmic Indigo (-1)
    return spin > 0 ? [14, 218, 240] : [22, 30, 54];
  }

  if (colorMode === 'cluster') {
    if (clusterId === spanningClusterId && spanningClusterId >= 0) {
      // Near criticality (spanning cluster < 82% of N), highlight fractal percolating cluster in Radiant Gold;
      // Deep in ordered phase (>= 82% of N), render the sea in deep ocean teal so minority droplets pop!
      return maxClusterFraction < 0.82 ? [250, 204, 21] : [20, 88, 138];
    }
    const baseRgb = CLUSTER_RGB[(Math.abs(clusterId) * 29 + 7) & 255];
    if (spin < 0) {
      return [
        Math.round(baseRgb[0] * 0.72),
        Math.round(baseRgb[1] * 0.72),
        Math.round(baseRgb[2] * 0.72),
      ];
    }
    return baseRgb;
  }

  if (colorMode === 'energy') {
    // Normalized energy in [-1, +1]: -1 = ground state (deep sapphire), +1 = excited domain wall / frustrated site (bright amber/crimson)
    const norm = Math.max(-1, Math.min(1, localE / Math.max(1, maxAbsE)));
    const t = 0.5 * (norm + 1.0); // [0, 1]
    const r = Math.round(16 + 239 * Math.pow(t, 0.85));
    const g = Math.round(30 + 185 * Math.pow(t, 1.6));
    const b = Math.round(185 * (1.0 - t) + 28);
    return [r, g, b];
  }

  // 'activity': recent spin-flip heatmap (0 = dark slate, 1 = hot neon magenta/cyan)
  const a = Math.max(0, Math.min(1, activity));
  const r = Math.round(18 + 237 * Math.pow(a, 0.65));
  const g = Math.round(24 + 195 * Math.pow(a, 1.75));
  const b = Math.round(44 + 211 * Math.pow(a, 0.8));
  return [r, g, b];
}

export const LatticeCanvas: React.FC = () => {
  const { geometry, latestFrame, colorMode, showBonds, params } =
    useSimulation();
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const offscreenRef = useRef<HTMLCanvasElement | null>(null);

  // Pan and zoom transform state
  const transformRef = useRef({ zoom: 1.0, panX: 0, panY: 0 });
  const isDraggingRef = useRef(false);
  const lastPointerRef = useRef({ x: 0, y: 0 });
  const [hoverInfo, setHoverInfo] = useState<HoverInfo | null>(null);

  // Keep latest props in a ref so imperative pan/zoom/resize redraws immediately even when paused
  const stateRef = useRef({
    geometry,
    latestFrame,
    colorMode,
    showBonds,
    J: params.J,
    h: params.h,
  });
  stateRef.current = {
    geometry,
    latestFrame,
    colorMode,
    showBonds,
    J: params.J,
    h: params.h,
  };

  const renderCanvas = useCallback(() => {
    const canvas = canvasRef.current;
    const {
      geometry: geom,
      latestFrame: frame,
      colorMode: cMode,
      showBonds: bondsOn,
      J,
      h,
    } = stateRef.current;
    if (!canvas || !geom || !frame) return;

    const dpr = window.devicePixelRatio || 1;
    const width = window.innerWidth;
    const height = window.innerHeight;
    if (canvas.width !== Math.round(width * dpr) || canvas.height !== Math.round(height * dpr)) {
      canvas.width = Math.round(width * dpr);
      canvas.height = Math.round(height * dpr);
    }

    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    ctx.save();
    ctx.scale(dpr, dpr);

    // Clear background with radial laboratory gradient
    const bgGrad = ctx.createRadialGradient(
      width * 0.5,
      height * 0.5,
      50,
      width * 0.5,
      height * 0.5,
      Math.max(width, height) * 0.75
    );
    bgGrad.addColorStop(0, '#0d1526');
    bgGrad.addColorStop(1, '#060911');
    ctx.fillStyle = bgGrad;
    ctx.fillRect(0, 0, width, height);

    const { coordsX, coordsY, bondSegments, bondPairs, L, N, lattice } = geom;
    const {
      spins,
      localEnergy,
      flipActivity,
      clusterIds,
      spanningClusterId,
      maxClusterSize,
    } = frame;
    const maxClusterFraction = maxClusterSize / Math.max(1, N);

    // Determine bounding box of Euclidean coordinates
    let minX = Infinity,
      maxX = -Infinity,
      minY = Infinity,
      maxY = -Infinity;
    for (let i = 0; i < N; i++) {
      const x = coordsX[i];
      const y = coordsY[i];
      if (x < minX) minX = x;
      if (x > maxX) maxX = x;
      if (y < minY) minY = y;
      if (y > maxY) maxY = y;
    }

    const spanX = Math.max(1, maxX - minX + 1.5);
    const spanY = Math.max(1, maxY - minY + 1.5);
    const baseScale =
      Math.min((width * 0.78) / spanX, (height * 0.78) / spanY) *
      transformRef.current.zoom;

    const centerX =
      width * 0.5 +
      transformRef.current.panX -
      (minX + maxX) * 0.5 * baseScale;
    const centerY =
      height * 0.5 +
      transformRef.current.panY -
      (minY + maxY) * 0.5 * baseScale;

    const zCoord =
      lattice === 'Triangular' ? 6 : lattice === 'Honeycomb' ? 3 : 4;
    const maxAbsE = Math.max(1, Math.abs(J) * zCoord + Math.abs(h));

    // Fast path for Square lattice when bonds are hidden: crisp hardware-accelerated offscreen ImageData
    if (lattice === 'Square' && !bondsOn) {
      if (!offscreenRef.current) {
        offscreenRef.current = document.createElement('canvas');
      }
      const off = offscreenRef.current;
      if (off.width !== L || off.height !== L) {
        off.width = L;
        off.height = L;
      }
      const offCtx = off.getContext('2d');
      if (offCtx) {
        const imgData = offCtx.createImageData(L, L);
        const data = imgData.data;
        for (let i = 0; i < N; i++) {
          const [r, g, b] = getSiteRgb(
            cMode,
            spins[i],
            localEnergy[i],
            flipActivity[i],
            clusterIds[i],
            spanningClusterId,
            maxClusterFraction,
            maxAbsE
          );
          const p = i * 4;
          data[p] = r;
          data[p + 1] = g;
          data[p + 2] = b;
          data[p + 3] = 255;
        }
        offCtx.putImageData(imgData, 0, 0);
        ctx.imageSmoothingEnabled = false;
        const drawX = centerX - 0.5 * baseScale;
        const drawY = centerY - 0.5 * baseScale;
        ctx.drawImage(off, drawX, drawY, L * baseScale, L * baseScale);

        // Outer frame glow
        ctx.strokeStyle =
          spanningClusterId >= 0 && cMode === 'cluster'
            ? 'rgba(250, 204, 21, 0.85)'
            : 'rgba(56, 189, 248, 0.35)';
        ctx.lineWidth =
          spanningClusterId >= 0 && cMode === 'cluster' ? 2.5 : 1.5;
        ctx.strokeRect(drawX, drawY, L * baseScale, L * baseScale);
      }
    } else {
      // Exact 2D Geometric Rendering for Triangular, Honeycomb, Kagome (and Square with bonds)
      ctx.translate(centerX, centerY);

      // 1. Render geometric bonds (distinguishing satisfied vs frustrated/broken bonds!)
      if (
        bondsOn ||
        lattice === 'Honeycomb' ||
        lattice === 'Kagome' ||
        lattice === 'Triangular'
      ) {
        const lineW = Math.max(0.9, Math.min(2.6, baseScale * 0.14));
        ctx.lineWidth = lineW;

        ctx.beginPath();
        const numBonds = bondPairs.length >> 1;
        for (let b = 0; b < numBonds; b++) {
          const u = bondPairs[2 * b];
          const v = bondPairs[2 * b + 1];
          const satisfied = J >= 0 ? spins[u] === spins[v] : spins[u] !== spins[v];
          if (satisfied) {
            const k = b * 4;
            ctx.moveTo(
              bondSegments[k] * baseScale,
              bondSegments[k + 1] * baseScale
            );
            ctx.lineTo(
              bondSegments[k + 2] * baseScale,
              bondSegments[k + 3] * baseScale
            );
          }
        }
        ctx.strokeStyle = 'rgba(56, 189, 248, 0.22)';
        ctx.stroke();

        // Draw frustrated / domain-wall bonds in glowing amber-rose
        ctx.beginPath();
        for (let b = 0; b < numBonds; b++) {
          const u = bondPairs[2 * b];
          const v = bondPairs[2 * b + 1];
          const satisfied = J >= 0 ? spins[u] === spins[v] : spins[u] !== spins[v];
          if (!satisfied) {
            const k = b * 4;
            ctx.moveTo(
              bondSegments[k] * baseScale,
              bondSegments[k + 1] * baseScale
            );
            ctx.lineTo(
              bondSegments[k + 2] * baseScale,
              bondSegments[k + 3] * baseScale
            );
          }
        }
        ctx.strokeStyle =
          cMode === 'energy'
            ? 'rgba(251, 146, 60, 0.72)'
            : 'rgba(244, 63, 94, 0.38)';
        ctx.stroke();
      }

      // 2. Render geometric sites
      const nodeRadius =
        lattice === 'Honeycomb'
          ? Math.max(1.8, baseScale * 0.34)
          : lattice === 'Kagome'
          ? Math.max(1.8, baseScale * 0.33)
          : Math.max(2.0, baseScale * 0.42);

      for (let i = 0; i < N; i++) {
        const [r, g, b] = getSiteRgb(
          cMode,
          spins[i],
          localEnergy[i],
          flipActivity[i],
          clusterIds[i],
          spanningClusterId,
          maxClusterFraction,
          maxAbsE
        );
        ctx.fillStyle = `rgb(${r},${g},${b})`;
        const sx = coordsX[i] * baseScale;
        const sy = coordsY[i] * baseScale;

        if (nodeRadius <= 2.6) {
          ctx.fillRect(
            sx - nodeRadius,
            sy - nodeRadius,
            nodeRadius * 2,
            nodeRadius * 2
          );
        } else {
          ctx.beginPath();
          ctx.arc(sx, sy, nodeRadius, 0, Math.PI * 2);
          ctx.fill();
        }
      }
    }

    ctx.restore();
  }, []);

  // Reset pan/zoom when lattice geometry or L changes
  useEffect(() => {
    transformRef.current = { zoom: 1.0, panX: 0, panY: 0 };
    renderCanvas();
  }, [geometry?.lattice, geometry?.L, renderCanvas]);

  // Redraw when simulation frame or visual mode updates
  useEffect(() => {
    renderCanvas();
  }, [
    geometry,
    latestFrame,
    colorMode,
    showBonds,
    params.J,
    params.h,
    renderCanvas,
  ]);

  // Redraw on window resize
  useEffect(() => {
    const onResize = () => renderCanvas();
    window.addEventListener('resize', onResize);
    return () => window.removeEventListener('resize', onResize);
  }, [renderCanvas]);

  // Wheel Zoom, Pointer Pan (Mouse + Touch), Double-Click Reset, and Site Hover Inspector
  const handleWheel = (e: React.WheelEvent<HTMLCanvasElement>) => {
    const factor = e.deltaY < 0 ? 1.12 : 0.89;
    transformRef.current.zoom = Math.max(
      0.35,
      Math.min(12.0, transformRef.current.zoom * factor)
    );
    requestAnimationFrame(renderCanvas);
  };

  const handleDoubleClick = () => {
    transformRef.current = { zoom: 1.0, panX: 0, panY: 0 };
    requestAnimationFrame(renderCanvas);
  };

  const handlePointerDown = (e: React.PointerEvent<HTMLCanvasElement>) => {
    if (e.button === 0 || e.pointerType === 'touch') {
      isDraggingRef.current = true;
      lastPointerRef.current = { x: e.clientX, y: e.clientY };
      e.currentTarget.setPointerCapture(e.pointerId);
    }
  };

  const handlePointerMove = (e: React.PointerEvent<HTMLCanvasElement>) => {
    if (isDraggingRef.current) {
      const dx = e.clientX - lastPointerRef.current.x;
      const dy = e.clientY - lastPointerRef.current.y;
      transformRef.current.panX += dx;
      transformRef.current.panY += dy;
      lastPointerRef.current = { x: e.clientX, y: e.clientY };
      setHoverInfo(null);
      requestAnimationFrame(renderCanvas);
      return;
    }

    if (!geometry || !latestFrame || e.pointerType === 'touch') return;
    const width = window.innerWidth;
    const height = window.innerHeight;
    const { coordsX, coordsY, N } = geometry;

    let minX = Infinity,
      maxX = -Infinity,
      minY = Infinity,
      maxY = -Infinity;
    for (let i = 0; i < N; i++) {
      if (coordsX[i] < minX) minX = coordsX[i];
      if (coordsX[i] > maxX) maxX = coordsX[i];
      if (coordsY[i] < minY) minY = coordsY[i];
      if (coordsY[i] > maxY) maxY = coordsY[i];
    }

    const spanX = Math.max(1, maxX - minX + 1.5);
    const spanY = Math.max(1, maxY - minY + 1.5);
    const baseScale =
      Math.min((width * 0.78) / spanX, (height * 0.78) / spanY) *
      transformRef.current.zoom;
    const centerX =
      width * 0.5 +
      transformRef.current.panX -
      (minX + maxX) * 0.5 * baseScale;
    const centerY =
      height * 0.5 +
      transformRef.current.panY -
      (minY + maxY) * 0.5 * baseScale;

    const worldX = (e.clientX - centerX) / baseScale;
    const worldY = (e.clientY - centerY) / baseScale;

    let bestIdx = -1;
    let bestDistSq = 0.45 * 0.45;
    for (let i = 0; i < N; i++) {
      const dx = coordsX[i] - worldX;
      const dy = coordsY[i] - worldY;
      const dSq = dx * dx + dy * dy;
      if (dSq < bestDistSq) {
        bestDistSq = dSq;
        bestIdx = i;
      }
    }

    if (bestIdx >= 0) {
      setHoverInfo({
        siteIdx: bestIdx,
        screenX: e.clientX,
        screenY: e.clientY,
        spin: latestFrame.spins[bestIdx],
        localE: latestFrame.localEnergy[bestIdx],
        clusterId: latestFrame.clusterIds[bestIdx],
        activity: latestFrame.flipActivity[bestIdx],
      });
    } else {
      setHoverInfo(null);
    }
  };

  const handlePointerUp = (e: React.PointerEvent<HTMLCanvasElement>) => {
    if (isDraggingRef.current) {
      isDraggingRef.current = false;
      try {
        e.currentTarget.releasePointerCapture(e.pointerId);
      } catch {
        // Ignore if pointer capture already released
      }
    }
  };

  return (
    <div
      style={{
        position: 'fixed',
        inset: 0,
        width: '100vw',
        height: '100vh',
        zIndex: 0,
      }}
    >
      <canvas
        ref={canvasRef}
        onWheel={handleWheel}
        onDoubleClick={handleDoubleClick}
        onPointerDown={handlePointerDown}
        onPointerMove={handlePointerMove}
        onPointerUp={handlePointerUp}
        onPointerCancel={handlePointerUp}
        style={{
          width: '100vw',
          height: '100vh',
          display: 'block',
          touchAction: 'none',
          cursor: isDraggingRef.current ? 'grabbing' : 'crosshair',
        }}
      />

      {hoverInfo && (
        <div
          style={{
            position: 'fixed',
            left: hoverInfo.screenX + 14,
            top: hoverInfo.screenY + 14,
            background: 'rgba(10, 15, 28, 0.92)',
            border: '1px solid rgba(56, 189, 248, 0.4)',
            borderRadius: 8,
            padding: '6px 10px',
            fontSize: 11,
            fontFamily: '"JetBrains Mono", monospace',
            color: '#e2e8f0',
            pointerEvents: 'none',
            backdropFilter: 'blur(8px)',
            boxShadow: '0 8px 20px rgba(0,0,0,0.5)',
            zIndex: 1000,
          }}
        >
          <div style={{ color: '#38bdf8', fontWeight: 600 }}>
            Site #{hoverInfo.siteIdx}
          </div>
          <div>
            Spin sᵢ:{' '}
            <span
              style={{
                color: hoverInfo.spin > 0 ? '#22d3ee' : '#f43f5e',
                fontWeight: 700,
              }}
            >
              {hoverInfo.spin > 0 ? '+1 (↑)' : '-1 (↓)'}
            </span>
          </div>
          <div>Local Eᵢ: {hoverInfo.localE.toFixed(2)}</div>
          <div>Cluster ID: #{hoverInfo.clusterId}</div>
          <div>Flip Activity: {(hoverInfo.activity * 100).toFixed(0)}%</div>
        </div>
      )}
    </div>
  );
};

export { CLUSTER_PALETTE };
