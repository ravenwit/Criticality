// ============================================================================
// Draggable, Resizable, Minimizable Glassmorphic Floating Window Container
// Supports both Mouse and Touch (Pointer Events) for cross-device LAN usage.
// ============================================================================

import { Minus, X } from 'lucide-react';
import React, { useRef } from 'react';
import { useSimulation, WindowId } from '../store/simulationStore';

interface FloatingWindowProps {
  id: WindowId;
  subtitle?: string;
  children: React.ReactNode;
}

export const FloatingWindow: React.FC<FloatingWindowProps> = ({
  id,
  subtitle,
  children,
}) => {
  const {
    windows,
    zenMode,
    focusWindow,
    moveWindow,
    resizeWindow,
    minimizeWindow,
    toggleWindow,
  } = useSimulation();
  const win = windows[id];
  const dragRef = useRef<{
    startX: number;
    startY: number;
    origX: number;
    origY: number;
  } | null>(null);
  const resizeRef = useRef<{
    startX: number;
    startY: number;
    origW: number;
    origH: number;
  } | null>(null);

  if (!win.isOpen || zenMode) return null;

  const handleHeaderPointerDown = (e: React.PointerEvent) => {
    if ((e.target as HTMLElement).closest('button')) return;
    e.preventDefault();
    focusWindow(id);
    dragRef.current = {
      startX: e.clientX,
      startY: e.clientY,
      origX: win.x,
      origY: win.y,
    };

    const onMove = (ev: PointerEvent) => {
      if (!dragRef.current) return;
      const nx = dragRef.current.origX + (ev.clientX - dragRef.current.startX);
      const ny = dragRef.current.origY + (ev.clientY - dragRef.current.startY);
      moveWindow(id, nx, ny);
    };

    const onUp = () => {
      dragRef.current = null;
      window.removeEventListener('pointermove', onMove);
      window.removeEventListener('pointerup', onUp);
      window.removeEventListener('pointercancel', onUp);
    };

    window.addEventListener('pointermove', onMove);
    window.addEventListener('pointerup', onUp);
    window.addEventListener('pointercancel', onUp);
  };

  const handleResizePointerDown = (e: React.PointerEvent) => {
    e.preventDefault();
    e.stopPropagation();
    focusWindow(id);
    resizeRef.current = {
      startX: e.clientX,
      startY: e.clientY,
      origW: win.width,
      origH: win.height,
    };

    const onMove = (ev: PointerEvent) => {
      if (!resizeRef.current) return;
      const nw =
        resizeRef.current.origW + (ev.clientX - resizeRef.current.startX);
      const nh =
        resizeRef.current.origH + (ev.clientY - resizeRef.current.startY);
      resizeWindow(id, nw, nh);
    };

    const onUp = () => {
      resizeRef.current = null;
      window.removeEventListener('pointermove', onMove);
      window.removeEventListener('pointerup', onUp);
      window.removeEventListener('pointercancel', onUp);
    };

    window.addEventListener('pointermove', onMove);
    window.addEventListener('pointerup', onUp);
    window.addEventListener('pointercancel', onUp);
  };

  return (
    <div
      onPointerDown={() => focusWindow(id)}
      style={{
        position: 'fixed',
        left: win.x,
        top: win.y,
        width: win.width,
        height: win.isMinimized ? 40 : win.height,
        zIndex: win.zIndex,
        background: 'rgba(12, 18, 32, 0.82)',
        backdropFilter: 'blur(16px) saturate(160%)',
        WebkitBackdropFilter: 'blur(16px) saturate(160%)',
        border: '1px solid rgba(148, 163, 184, 0.22)',
        borderRadius: 12,
        boxShadow:
          '0 18px 42px rgba(0, 0, 0, 0.65), inset 0 1px 0 rgba(255, 255, 255, 0.08)',
        display: 'flex',
        flexDirection: 'column',
        overflow: 'hidden',
        transition: 'height 0.14s ease',
        userSelect: 'none',
      }}
    >
      {/* Window Title Bar */}
      <div
        onPointerDown={handleHeaderPointerDown}
        style={{
          height: 38,
          minHeight: 38,
          padding: '0 12px',
          background:
            'linear-gradient(90deg, rgba(30, 41, 59, 0.75), rgba(15, 23, 42, 0.75))',
          borderBottom: win.isMinimized
            ? 'none'
            : '1px solid rgba(148, 163, 184, 0.16)',
          display: 'flex',
          alignItems: 'center',
          justifyContent: 'space-between',
          cursor: 'grab',
          touchAction: 'none',
        }}
      >
        <div style={{ display: 'flex', alignItems: 'center', gap: 8 }}>
          <span
            style={{
              width: 8,
              height: 8,
              borderRadius: '50%',
              background: '#38bdf8',
              boxShadow: '0 0 8px #38bdf8',
            }}
          />
          <span
            style={{
              fontSize: 12.5,
              fontWeight: 600,
              color: '#f1f5f9',
              letterSpacing: '0.02em',
            }}
          >
            {win.title}
          </span>
          {subtitle && (
            <span
              style={{
                fontSize: 10.5,
                color: '#94a3b8',
                fontFamily: '"JetBrains Mono", monospace',
              }}
            >
              {subtitle}
            </span>
          )}
        </div>

        <div style={{ display: 'flex', alignItems: 'center', gap: 5 }}>
          <button
            onClick={() => minimizeWindow(id)}
            title={win.isMinimized ? 'Expand' : 'Minimize'}
            style={{
              width: 22,
              height: 22,
              borderRadius: 6,
              border: 'none',
              background: 'rgba(148, 163, 184, 0.12)',
              color: '#cbd5e1',
              display: 'flex',
              alignItems: 'center',
              justifyContent: 'center',
              cursor: 'pointer',
            }}
          >
            <Minus size={13} />
          </button>
          <button
            onClick={() => toggleWindow(id)}
            title="Close Window"
            style={{
              width: 22,
              height: 22,
              borderRadius: 6,
              border: 'none',
              background: 'rgba(244, 63, 94, 0.18)',
              color: '#fda4af',
              display: 'flex',
              alignItems: 'center',
              justifyContent: 'center',
              cursor: 'pointer',
            }}
          >
            <X size={13} />
          </button>
        </div>
      </div>

      {/* Window Content Body */}
      {!win.isMinimized && (
        <div
          style={{
            flex: 1,
            padding: 12,
            overflowY: 'auto',
            overflowX: 'hidden',
            display: 'flex',
            flexDirection: 'column',
            gap: 10,
            fontSize: 12,
            color: '#e2e8f0',
          }}
        >
          {children}
        </div>
      )}

      {/* Bottom-Right Resize Grip */}
      {!win.isMinimized && (
        <div
          onPointerDown={handleResizePointerDown}
          style={{
            position: 'absolute',
            right: 0,
            bottom: 0,
            width: 16,
            height: 16,
            cursor: 'nwse-resize',
            touchAction: 'none',
            background:
              'linear-gradient(135deg, transparent 50%, rgba(148, 163, 184, 0.45) 50%)',
            borderBottomRightRadius: 12,
          }}
        />
      )}
    </div>
  );
};
