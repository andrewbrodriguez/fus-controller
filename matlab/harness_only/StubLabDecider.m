function newVoltage = StubLabDecider(bigindx, curindx)
%STUBLABDECIDER  Test stand-in for the lab's ScopeTool_Decider. HARNESS ONLY: never installed on the lab PC.
%
%   Same signature and the same kinds of side effects on `parameters` as ScopeTool_Decider (it writes NMCavH2/SUBH/UH/WB,
%   flagtrack and NMVoltageAverage at the burst's column and returns a voltage), with a deterministic rule that moves the
%   voltage on every burst so that "the wrapper returned the base decider's voltage" is not a vacuous check.
%   The real one is exercised by check_real_decider.m when the lab's NewScopeTool folder is present.

global parameters
curspect = parameters.NMs(:, bigindx);
a = sum(curspect(isfinite(curspect)));
if ~(isfield(parameters, 'ReplayLevels') && parameters.ReplayLevels)   % the replay harness stores the recording's own
    parameters.NMCavH2(bigindx) = 20 * log10(max(a, eps));                 % NMCavH2/NMCavWB (20 x HH, WB) for this burst
    parameters.NMCavWB(bigindx) = 0.75;
end
parameters.NMCavSUBH(bigindx) = 0.25 * curindx;
parameters.NMCavUH(bigindx) = 0.5;
parameters.flagtrack(bigindx) = 2;
parameters.NMVoltageAverage(end+1) = parameters.curVoltage;
newVoltage = parameters.curVoltage * (1 + 0.05 * sin(curindx)) + 1e-4 * mod(bigindx, 7);
end
