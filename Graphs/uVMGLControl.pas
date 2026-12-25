{
  This file is part of newVM.
  Copyright (C) 2026 Howard Dent
  SPDX-License-Identifier: GPL-3.0-or-later

  newVM is free software: you can redistribute it and/or modify it under
  the terms of the GNU General Public License as published by the Free
  Software Foundation, either version 3 of the License, or (at your
  option) any later version. It is distributed WITHOUT ANY WARRANTY; see
  the file LICENSE at the top of the repository for details.
}

unit uVMGLControl;

{ TVMGLControl: TOpenGLControl with a fix for a memory leak in the LCL's
  Cocoa widgetset. Every OpenGL view in newVM (the TVMPlot* controls and the
  demos' map/field views) descends from it instead of TOpenGLControl.

  THE LEAK (macOS, LCL Cocoa, found 2026-12-25 in demos/Chebyshev/3DChebBVP_FPC):
  a paint message with no DC makes TWinControl.PaintHandler call
  BeginPaint, which on Cocoa is GetDC. An OpenGL view has no Cocoa drawing
  context of its own, so GetDC creates a new TCocoaContext - with a default
  brush and region, three heap blocks, ~230 bytes (cocoawinapi.inc,
  TCocoaWidgetSet.GetDC). The matching EndPaint is the base
  TWidgetSet.EndPaint, which returns 1 and never calls ReleaseDC, so the
  context is never freed. That is one leak per repaint: dragging to rotate a
  plot repaints continuously, and heaptrc then lists thousands of blocks at
  exit. heaptrc traces, symbolised: TCocoaContext.Create <- GetDC <-
  BeginPaint <- TWinControl.PaintHandler <- TWinControl.WMPaint <-
  TCustomOpenGLControl.WMPaint.

  THE FIX: when a paint message arrives without a DC, take one with GetDC
  and hand it down, so PaintHandler skips BeginPaint, then give it back
  with ReleaseDC, which does free a context GetDC created. OpenGL rendering
  never draws through this DC (only TCustomOpenGLControl's no-GL fallback
  rectangle would), so nothing else changes. Other widgetsets are left
  alone. }

{$mode objfpc}{$H+}

interface

uses
  Classes, Controls, LCLType, LMessages, OpenGLContext;

type
  TVMGLControl = class(TOpenGLControl)
  protected
    procedure WMPaint(var Message: TLMPaint); message LM_PAINT;
  end;

implementation

uses
  LCLIntf;

procedure TVMGLControl.WMPaint(var Message: TLMPaint);
{$IFDEF LCLCocoa}
var
  DC: HDC;
begin
  if (Message.DC <> 0) or not HandleAllocated then begin
    inherited WMPaint(Message);
    Exit;
  end;
  DC := GetDC(Handle);
  Message.DC := DC;
  try
    inherited WMPaint(Message);
  finally
    Message.DC := 0;
    ReleaseDC(Handle, DC);
  end;
end;
{$ELSE}
begin
  inherited WMPaint(Message);
end;
{$ENDIF}

end.
