function [vv, ee] = VelmexCOM(varargin)
%VELMEXCOM  HARNESS-ONLY emulated Velmex motor controller: no motor, every command answers 'R' (ready), as the real one does after a move.
global EMU %#ok<GVMIS>
vv = 'R'; ee = '';
if isstruct(EMU), EMU.motor_commands = EMU.motor_commands + 1; end
end
