function er = MyniScopeInitiateMeasurement(h) %#ok<INUSD>
%MYNISCOPEINITIATEMEASUREMENT  HARNESS-ONLY emulated PicoScope 3403D arm call (Devices/PicoScope3403Dn): nothing to arm.
global EMU %#ok<GVMIS>
if isstruct(EMU), EMU.armed = EMU.armed + 1; end
er = 1;
end
