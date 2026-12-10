function [curwf, curwfstruct, curff, curffstruct, er] = MyniScopeReadFFTnew(vi, ChannelList1, wfcnt, timeout, ffttype) %#ok<INUSL>
%MYNISCOPEREADFFTNEW  HARNESS-ONLY emulated PicoScope 3403D (same outputs as Devices/PicoScope3403Dn/MyniScopeReadFFTnew.m).
%   Serves one recorded session (EMU.R, from matlab/replay_data/replay_mouseNN.mat) instead of measuring:
%     called from getDummys        the session's zero-volt spectra (NMPREs) in turn, times EMU.dummy_scale
%     called from sonication_data  the recorded spectrum of (parameters.current_SSN, parameters.index)
%   Only the 241 recorded bins around 2*f0 hold data; the rest of the spectrum is a fixed positive floor. The waveform is
%   zeros (KeepTimeData is off in the trial). The caller is told apart by its line in ScopeToolController (dbstack).
%   EMU.stop_at = [target burst] makes the operator press STOP during that burst's read: niscope.STOP = 1, which the controller
%   meets right after the read (line 541) and drops the burst, as for the button's callback.
global niscope parameters handles EMU %#ok<GVMIS>
if ffttype ~= 2, error('emulated scope: only ffttype 2 (linear amplitude) is emulated'); end
st = dbstack;
line = NaN; if numel(st) >= 2, line = st(2).line; end
spec = EMU.floor;
if line == EMU.dummy_line
    c = mod(parameters.NMpresonication_N, size(EMU.R.NMPREs, 2)) + 1;
    spec = spec * EMU.dummy_scale;
    spec(EMU.idx) = EMU.R.NMPREs(:, c) * EMU.dummy_scale;
    EMU.served_dummy = EMU.served_dummy + 1;
elseif line == EMU.son_line
    k = parameters.current_SSN; i = parameters.index;
    col = find(EMU.R.Sub_Sonication_Index == k & EMU.R.Burst_Number == i, 1);
    if isempty(col), EMU.served_beyond = EMU.served_beyond + 1;
    else, spec(EMU.idx) = EMU.R.NMs(:, col); EMU.served_burst = EMU.served_burst + 1;
    end
    if ~isempty(EMU.stop_at) && k == EMU.stop_at(1) && i == EMU.stop_at(2)
        niscope.STOP = 1;                      % the operator presses STOP while this burst is being read (the button's callback)
        EMU.stop_at = []; EMU.stops = EMU.stops + 1;
    end
else
    error('emulated scope: called from an unexpected place (%s line %d)', st(min(2, end)).name, line);
end
curwf = zeros(niscope.NumSamples, 1);
try
    curwfstruct.absoluteInitialX = toc(handles.niscope.tic);
catch
    curwfstruct.absoluteInitialX = now; %#ok<TNOW1>
end
curwfstruct.relativeInitialX = 0; curwfstruct.xIncrement = 1 / niscope.SampleRate; curwfstruct.actualSamples = niscope.NumSamples;
curwfstruct.offset = nan; curwfstruct.gain = nan; curwfstruct.reserved1 = nan; curwfstruct.reserved2 = nan;
curff = spec;
curffstruct = struct('absoluteInitialX', 0, 'relativeInitialX', 0, 'xIncrement', nan, 'actualSamples', 2 * niscope.ffsize, ...
                     'offset', 0, 'gain', 0, 'reserved1', 0, 'reserved2', 0);
er.error = 0; er.errorstring = 'nope.'; er.errorMessage = '';
end
