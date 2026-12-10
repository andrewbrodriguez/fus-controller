function varargout = dose_update(action, varargin)
%DOSE_UPDATE  Online 2nd-harmonic dose for the NewScopeTool delivery readout. Read-only.
%
%   s = dose_update('new')                       fresh engine state
%   s = dose_update('step', s, P, big)           catch up on burst columns s.last_big+1 : big of P
%   [d, n, k] = dose_update('dose', s, ssn)      dose, bursts seen and bursts skipped for one target
%   [B, nb] = dose_update('baseline', s, ssn)    the baseline that target's dose is divided by, and its burst count
%   f0 = dose_update('f0', P)                    the carrier the window is centred on: NMDoseF0 if set, else f_0
%   t = dose_update('start', P, ssn)             parameters.StartTime(ssn) when it is a usable time, else NaN
%   tf = dose_update('current', P, ssn)          whether the fields ScopeTool_Decider_Dose stored for target ssn belong to the firing
%                                                the controller has now (the stamp NMDoseStart equals StartTime(ssn)); true when
%                                                that cannot be told (no NMDoseStart, or StartTime unknown)
%
%   P is NewScopeTool's `parameters` (or any struct with the same fields). NOTHING IN P IS MODIFIED.
%   Fields read: NMs, NMPREs, NMpresonication_N, f, f_0, Sub_Sonication_Index, Burst_Number, and, when they exist,
%   NMDoseBaseline and NMDoseBaselineN (the per-target baselines ScopeTool_Decider_Dose records) with NMDoseStart (the
%   StartTime it stamped them with), StartTime (when each target's firing began) and NMDoseF0 (the carrier to centre the
%   window on, in place of f_0; see below).
%
%   Dose is what the delivery models were fit on (src/fus/online.py is the Python twin; the definition is
%   docs/newscopetool-integration/integration-spec.md section 2):
%       A_j  = sum of the LINEAR magnitude spectrum over the 41 bins centred on the bin nearest 2*f_0
%              (2*NMDoseF0 when that is set: the training files stored the FIRST AWG's frequency as f_0, the lab's
%              two-AWG Controller Scripts store the mean of the two, F and F + 31 Hz, which moves the window 2 bins;
%              parameters.NMDoseF0 = AWG.AWG1.Frequency puts it where training had it)
%       B    = mean of A_j over the zero-volt baseline bursts
%       dose = (5 + sum over the target's bursts of A_j / B) / 1e4
%   There is no logarithm, no clipping and no time integral. NMCavH2 is a different number (dB of a mean
%   of logs, relative to a per-session baseline) and is not used.
%
%   BASELINES. NewScopeTool zeroes NMPREs before every target (init_current_sonication_data) and records zero-volt
%   bursts (getDummys) only for the first target of each SONICATE press. So the engine keeps the latest usable NMPREs
%   as s.B, and fixes EACH TARGET'S baseline when it processes that target's first burst: the baseline the decider
%   recorded for the target (NMDoseBaseline) if there is one and it is current (see RECORDS), else s.B. A later, different NMPREs (a second press)
%   applies to the targets that start after it and never changes a target that has already started. A target fired
%   again (its Burst_Number restarts, with a different first burst) starts over and takes the baseline current then.
%   Zero-volt bursts are in NMPREs only while the first target of a press runs, so a call that finds new ones gives
%   them to that target only; another target first seen in the same call (a catch-up after a Reset, or after skipped
%   calls) was fired before them and gets the baseline before them, or none: no dose rather than a wrong one. With no
%   s.B and no recorded baseline nothing is processed yet: the columns wait (the window says there is no baseline).
%
%   If `big` falls below what was already processed (a target was run again, or a new run began), all the columns are
%   processed again: up to `big`, and the other targets' later columns (the controller clears only the fired target's
%   block, so they still hold those targets' last firing; a new run has cleared them). A target whose first burst and
%   firing (parameters.StartTime, set as its timer starts) are unchanged keeps its baseline; identical spectra in a new
%   firing (recorded data replayed) do not. NewScopeTool lays targets out in blocks of NBurstsForSonication columns, so `big`
%   can jump over unused columns: those have Sub_Sonication_Index = NaN and are skipped. A call that skips bursts
%   loses nothing: the loop catches up.
%
%   RECORDS. The decider stamps each target's fields (NMDoseBaseline, NMDoseBaselineN, NMDoseStopBurst, its NMDose columns) with
%   the StartTime of the firing it wrote them for (NMDoseStart). The controller's Initialize sets the plain decider back and
%   init_sonication_data leaves those fields alone, and an operator can select another decider mid-session: a record of an
%   earlier firing then outlives it. A record is used only when its stamp equals StartTime(ssn) now; otherwise the target takes
%   the latest zero-volt bursts as if there were no record (or waits, with none). No NMDoseStart field, or no StartTime: trusted.
%
%   A burst whose window sum is NaN or not positive is skipped and counted. s.err explains why no dose can
%   be produced (empty when nothing is wrong). This function never throws on bad data.

switch lower(action)
    case 'new'
        varargout{1} = new_();
    case 'step'
        varargout{1} = step_(varargin{:});
    case 'dose'
        [varargout{1:3}] = dose_(varargin{:});
    case 'baseline'
        [varargout{1:2}] = ssn_baseline_(varargin{:});
    case 'f0'
        varargout{1} = dose_f0_(varargin{:});
    case 'start'
        varargout{1} = start_(varargin{:});
    case 'current'
        varargout{1} = current_(varargin{:});
    otherwise
        error('dose_update:action', 'unknown action %s', action);
end
end

% ------------------------------------------------------------------------------------------------
function s = new_()
s = struct('half', 20, 'offset', 5, 'min_baseline', 3, 'scale', 1e4, ...
           'B', NaN, 'n_baseline', 0, 'f0_used', NaN, 'W', [], 'last_big', 0, 'err', '', ...
           'ssn_sum', zeros(1, 0), 'ssn_n', zeros(1, 0), 'ssn_skipped', zeros(1, 0), ...
           'ssn_last_burst', zeros(1, 0), 'ssn_B', zeros(1, 0), 'ssn_nb', zeros(1, 0), 'ssn_first', zeros(1, 0), ...
           'ssn_start', zeros(1, 0), 'prev_B', zeros(1, 0), 'prev_nb', zeros(1, 0), 'prev_first', zeros(1, 0), ...
           'prev_start', zeros(1, 0), 'dose_by_col', zeros(1, 0), ...
           'ctx', struct('fresh', false, 'B0', NaN, 'nb0', 0, 'cur', NaN));
end

function f0 = dose_f0_(P)
% The carrier the dose window is centred on: parameters.NMDoseF0 when it is a positive number, else f_0 (header).
f0 = NaN;
if isfield(P, 'f_0') && isnumeric(P.f_0) && isscalar(P.f_0), f0 = double(P.f_0); end
if isfield(P, 'NMDoseF0') && isnumeric(P.NMDoseF0) && isscalar(P.NMDoseF0) && isfinite(P.NMDoseF0) && P.NMDoseF0 > 0
    f0 = double(P.NMDoseF0);
end
end

function tf = usable_(x)
tf = isscalar(x) && isfinite(x) && x > 0;
end

function s = reset_(s, keep_baseline)
if ~keep_baseline
    s.B = NaN;
    s.n_baseline = 0;
    s.prev_B = zeros(1, 0);
    s.prev_nb = zeros(1, 0);
    s.prev_first = zeros(1, 0);
    s.prev_start = zeros(1, 0);
end
s.last_big = 0;
s.ssn_sum = zeros(1, 0);
s.ssn_n = zeros(1, 0);
s.ssn_skipped = zeros(1, 0);
s.ssn_last_burst = zeros(1, 0);
s.ssn_B = zeros(1, 0);
s.ssn_nb = zeros(1, 0);
s.ssn_first = zeros(1, 0);
s.ssn_start = zeros(1, 0);
s.dose_by_col = zeros(1, 0);
end

function [ok, B, nb, neg] = baseline_now_(s, P)
% The zero-volt bursts NMPREs holds right now, if usable. neg: their window sums are negative, which a linear amplitude
% spectrum cannot give (a dB one does).
ok = false; B = NaN; nb = 0; neg = false;
if ~isfield(P, 'NMPREs') || isempty(P.NMPREs), return; end
n = 0;
if isfield(P, 'NMpresonication_N') && ~isempty(P.NMpresonication_N), n = P.NMpresonication_N; end
n = min(n, size(P.NMPREs, 2));
if n < s.min_baseline, return; end
areas = sum(P.NMPREs(s.W, 1:n), 1);
neg = any(areas < 0);
good = isfinite(areas) & areas > 0;
if nnz(good) < s.min_baseline, return; end
B = mean(areas(good));
nb = nnz(good);
ok = true;
end

function s = grow_(s, ssn)
n0 = numel(s.ssn_sum);
if ssn > n0
    s.ssn_sum(n0+1:ssn) = 0;
    s.ssn_n(n0+1:ssn) = 0;
    s.ssn_skipped(n0+1:ssn) = 0;
    s.ssn_last_burst(n0+1:ssn) = 0;
    s.ssn_B(n0+1:ssn) = NaN;
    s.ssn_nb(n0+1:ssn) = 0;
    s.ssn_first(n0+1:ssn) = NaN;
    s.ssn_start(n0+1:ssn) = NaN;
end
end

function [B, nb] = record_(P, ssn)
% The baseline ScopeTool_Decider_Dose recorded for this target (parameters.NMDoseBaseline), if usable.
B = NaN; nb = 0;
if ~isfield(P, 'NMDoseBaseline') || ~isnumeric(P.NMDoseBaseline) || numel(P.NMDoseBaseline) < ssn, return; end
b = double(P.NMDoseBaseline(ssn));
if ~usable_(b) || ~current_(P, ssn), return; end
B = b;
if isfield(P, 'NMDoseBaselineN') && isnumeric(P.NMDoseBaselineN) && numel(P.NMDoseBaselineN) >= ssn
    nb = double(P.NMDoseBaselineN(ssn));
end
end

function [any_ok, nb] = records_(P)
% Whether the decider recorded any usable baseline, and the largest burst count behind one.
any_ok = false; nb = 0;
if ~isfield(P, 'NMDoseBaseline') || ~isnumeric(P.NMDoseBaseline), return; end
b = double(P.NMDoseBaseline(:)');
good = isfinite(b) & b > 0;
for k = find(good), good(k) = current_(P, k); end
any_ok = any(good);
if any_ok && isfield(P, 'NMDoseBaselineN') && isnumeric(P.NMDoseBaselineN) && numel(P.NMDoseBaselineN) == numel(b)
    n = double(P.NMDoseBaselineN(:)');
    nb = max(n(good));
end
end

function s = remember_(s)
% Before the columns are processed again: what each processed target had (see stash_).
for k = 1:numel(s.ssn_n)
    if s.ssn_n(k) > 0, s = stash_(s, k); end
end
end

function s = stash_(s, k)
% Keep what target k had before it is started over, so that the same columns processed again keep their baseline.
if k > numel(s.prev_B)
    s.prev_B(end+1:k) = NaN; s.prev_nb(end+1:k) = 0; s.prev_first(end+1:k) = NaN; s.prev_start(end+1:k) = NaN;
end
s.prev_B(k) = s.ssn_B(k);
s.prev_nb(k) = s.ssn_nb(k);
s.prev_first(k) = s.ssn_first(k);
s.prev_start(k) = s.ssn_start(k);
end

function t = start_(P, ssn)
% When the controller started this target's current firing (parameters.StartTime(ssn) = now as its timer starts; 0 before
% the first): it tells the same firing processed again from a new one whose spectra are identical (a replay of recorded
% data). NaN when unknown.
t = NaN;
if isfield(P, 'StartTime') && isnumeric(P.StartTime) && numel(P.StartTime) >= ssn
    v = double(P.StartTime(ssn));
    if isfinite(v) && v > 0, t = v; end
end
end

function tf = current_(P, ssn)
% Whether the fields ScopeTool_Decider_Dose stored for target ssn belong to the firing the controller has now: the decider stamps
% them with that firing's StartTime (NMDoseStart). True when it cannot be told: no NMDoseStart (a session stored before the stamp
% existed) or no usable StartTime.
tf = true;
st = start_(P, ssn);
if isnan(st) || ~isfield(P, 'NMDoseStart') || ~isnumeric(P.NMDoseStart), return; end
tf = numel(P.NMDoseStart) >= ssn && double(P.NMDoseStart(ssn)) == st;
end

function s = fix_baseline_(s, P, ssn, a)
% A target's first burst: fix the baseline its dose is divided by (see the header, BASELINES). The same first burst of the
% same firing as before (the same columns processed again) keeps the baseline it had; a new firing does not.
st = start_(P, ssn);
if ssn <= numel(s.prev_first) && usable_(a) && usable_(s.prev_B(ssn)) && s.prev_first(ssn) == a && ...
        (isnan(s.prev_start(ssn)) || isnan(st) || s.prev_start(ssn) == st)
    s.ssn_B(ssn) = s.prev_B(ssn);
    s.ssn_nb(ssn) = s.prev_nb(ssn);
else
    [Br, nbr] = record_(P, ssn);
    if usable_(Br)
        s.ssn_B(ssn) = Br;                       % what the decider recorded for this target
        s.ssn_nb(ssn) = nbr;
    elseif s.ctx.fresh && ssn ~= s.ctx.cur
        s.ssn_B(ssn) = s.ctx.B0;                 % fired before the zero-volt bursts this call found (header, BASELINES)
        s.ssn_nb(ssn) = s.ctx.nb0;
    else
        s.ssn_B(ssn) = s.B;                      % the latest zero-volt bursts (NaN if there are none)
        s.ssn_nb(ssn) = s.n_baseline;
    end
end
s.ssn_first(ssn) = a;
s.ssn_start(ssn) = st;
end

function s = step_(s, P, big)
NEG_ = 'zero-volt spectra have negative 2nd-harmonic sums: dB, not linear amplitude? (niscope.ffttype must be 2)';
f = P.f(:);
f0 = dose_f0_(P);
if isempty(s.W) || f0 ~= s.f0_used
    [~, i0] = min(abs(f - 2 * f0));
    if i0 - s.half < 1 || i0 + s.half > numel(f)
        s.W = [];
        s.err = 'the 2nd-harmonic window runs off the frequency axis';
        return
    end
    s.W = (i0 - s.half):(i0 + s.half);
    s.f0_used = f0;
    s.err = '';
    s = reset_(s, false);                       % a different carrier invalidates everything
end
[ok, Bn, nb, neg] = baseline_now_(s, P);
if neg
    s.err = NEG_;
elseif ok && strcmp(s.err, NEG_)
    s.err = '';
end
s.ctx = struct('fresh', false, 'B0', s.B, 'nb0', s.n_baseline, 'cur', NaN);
if ok && (~usable_(s.B) || abs(Bn - s.B) > 1e-9 * s.B)
    s.B = Bn;                                   % the latest zero-volt bursts: for the targets that start from now on
    s.n_baseline = nb;
    s.ctx.fresh = true;
end
if ~usable_(s.B)
    [rec, nrec] = records_(P);
    if ~rec, return; end                        % nothing to divide by yet: the columns wait
    s.n_baseline = max(s.n_baseline, nrec);     % only the decider's records: their burst count, for the settings check
end
N = min([size(P.NMs, 2), numel(P.Sub_Sonication_Index), numel(P.Burst_Number)]);
big = min(big, N);
if big >= 1 && isfinite(P.Sub_Sonication_Index(big)), s.ctx.cur = round(P.Sub_Sonication_Index(big)); end
rebuild = big < s.last_big;
if rebuild
    s = remember_(s);
    s = reset_(s, true);                        % a target was run again, or a new run began: process the columns again
end
if numel(s.dose_by_col) < big
    s.dose_by_col(end+1:big) = NaN;
end
for j = s.last_big+1 : big
    s = col_(s, P, j);
end
s.last_big = big;
if rebuild
    % The controller clears only the fired target's block of columns, so the other targets' later columns still hold
    % their last firing: keep them (a new run has cleared them, and they are skipped). The fired target's own columns
    % beyond `big` are left for the index to reach.
    cur = NaN;
    if big >= 1, cur = P.Sub_Sonication_Index(big); end
    for j = big+1 : N
        q = P.Sub_Sonication_Index(j);
        if isfinite(q) && isfinite(cur) && round(q) == round(cur), continue; end
        s = col_(s, P, j);
    end
end
end

function s = col_(s, P, j)
% One column: add its 2nd-harmonic area to its target's dose.
ssn = P.Sub_Sonication_Index(j);
if ~isfinite(ssn) || ssn < 1, return; end
ssn = round(ssn);
s = grow_(s, ssn);
a = sum(P.NMs(s.W, j));
bn = P.Burst_Number(j);
if isfinite(bn)
    if bn <= s.ssn_last_burst(ssn)              % the same target again: start it over
        if s.ssn_n(ssn) > 0, s = stash_(s, ssn); end
        s.ssn_sum(ssn) = 0; s.ssn_n(ssn) = 0; s.ssn_skipped(ssn) = 0; s.ssn_last_burst(ssn) = 0;
    end
    s.ssn_last_burst(ssn) = bn;
end
if s.ssn_n(ssn) == 0
    s = fix_baseline_(s, P, ssn, a);
elseif ~usable_(s.ssn_B(ssn))
    [Br, nbr] = record_(P, ssn);                 % started without a baseline: the decider's record, once there is one
    if usable_(Br), s.ssn_B(ssn) = Br; s.ssn_nb(ssn) = nbr; end
end
s.ssn_n(ssn) = s.ssn_n(ssn) + 1;
if isfinite(a) && a > 0
    s.ssn_sum(ssn) = s.ssn_sum(ssn) + a;
else
    s.ssn_skipped(ssn) = s.ssn_skipped(ssn) + 1;
end
if numel(s.dose_by_col) < j
    s.dose_by_col(end+1:j) = NaN;
end
if usable_(s.ssn_B(ssn))
    s.dose_by_col(j) = (s.offset + s.ssn_sum(ssn) / s.ssn_B(ssn)) / s.scale;
end
end

function [d, n, k] = dose_(s, ssn)
d = NaN; n = 0; k = 0;
if ssn < 1 || ssn > numel(s.ssn_n), return; end
n = s.ssn_n(ssn);
k = s.ssn_skipped(ssn);
if n == 0 || ~usable_(s.ssn_B(ssn)), d = NaN; return; end
d = (s.offset + s.ssn_sum(ssn) / s.ssn_B(ssn)) / s.scale;
end

function [B, nb] = ssn_baseline_(s, ssn)
B = NaN; nb = 0;
if ssn < 1 || ssn > numel(s.ssn_B), return; end
B = s.ssn_B(ssn);
nb = s.ssn_nb(ssn);
end
