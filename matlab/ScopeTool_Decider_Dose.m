function newVoltage = ScopeTool_Decider_Dose(bigindx, curindx)
%SCOPETOOL_DECIDER_DOSE  The lab's ScopeTool_Decider, unchanged, plus the 2nd-harmonic dose and the delivery readout.
%
%   WHAT IT DOES
%   Every burst it calls ScopeTool_Decider(bigindx, curindx) and returns that voltage. Then, from the spectra the controller
%   has already stored, it works out the target's dose so far (the 2nd-harmonic dose the delivery models were fit on:
%   dose_update.m, integration-spec.md section 2) and looks up "if stopped now" in delivery_models.json. Both are written
%   into `parameters` (so they are saved with the data) and printed every few bursts. The voltage is NOT changed, with one
%   opt-in exception, the dose stop below, which is off unless you set it.
%
%   SELECT IT   in your Controller Script, AFTER the line that calls ScopeToolController (that call sets the default decider):
%       parameters.CONTROLLERNAME = 'ScopeTool_Decider_Dose';
%       parameters.NMmaxDose      = inf;                    % optional dose stop, see below; inf = off (the default)
%       parameters.NMDoseF0       = AWG.AWG1.Frequency;     % two-AWG set-ups (the 2XD computer): centre the dose window
%                                                           % where training had it (f_0 is the mean of the two AWGs, 15.5 Hz
%                                                           % above the first; without this line the doses run ~1% high)
%   Go back to the plain decider at any time, also in the middle of a session (the controller reads the name every burst):
%       parameters.CONTROLLERNAME = 'ScopeTool_Decider';
%   Then call it once with no arguments, still before SONICATE:
%       ScopeTool_Decider_Dose
%   which loads the models and runs the code once, so that the first burst does not pay for it (about 20 ms when MATLAB's
%   Java is already running, about 0.6 s in a fresh MATLAB: a lot of a 1 s Cycle). It prints one line saying what is
%   ready. Without it everything still works, and the first burst of the session is slow and says so.
%   Pressing SONICATE after changing the number of targets makes the controller initialise again, which sets the plain
%   decider back: select this one again (the readout window, if installed, says which decider is active).
%
%   WHAT IT STORES (1-by-N, N = NumberOfSubSonications * NBurstsForSonication, the controller's own column layout)
%       parameters.NMDose        dose of the burst's target after this burst (NaN: no dose yet)
%       parameters.NMDeliveryQ   5-by-N  predicted fraction of GFP+ cells, quantiles 5/25/50/75/95 % (NaN unless state 1)
%       parameters.NMDoseState   0 no dose yet | 1 prediction ok | 2 dose below the models' range | 3 above it
%                                | 4 acquisition settings not validated for these models
%                                | 5 BubbleBeat: a harmonic/wideband feature outside the range it was fit on
%       parameters.NMDoseLevel   BubbleBeat's level and sync terms (logit) behind the burst's prediction; NaN while a term
%       parameters.NMDoseSync    is off (bubble_update.m) and for the dose-only models
%       parameters.NMDoseStopBurst   1-by-NumberOfSubSonications: burst at which the dose stop ended the target (0: never)
%       parameters.NMDoseBaseline    1-by-NumberOfSubSonications: the zero-volt baseline each target's dose is divided by (the
%       parameters.NMDoseBaselineN   2nd-harmonic window sum averaged over NMDoseBaselineN bursts). The controller zeroes NMPREs
%                                before every target, so these let the readout window (after its Reset) or this decider (after
%                                a `clear`) rebuild every target's dose mid-session; each target keeps the baseline of the
%                                zero-volt bursts current when it started (a second SONICATE press brings new ones)
%       parameters.NMDoseStart   1-by-NumberOfSubSonications: the controller's StartTime of the firing these per-target fields were
%                                written for. The controller's Initialize sets the plain decider back and leaves these fields alone, and
%                                an operator can switch deciders mid-session, so fields of an earlier firing can outlive it: the readout
%                                trusts a target's NMDoseBaseline, NMDoseBaselineN and NMDoseStopBurst only when this equals StartTime
%       parameters.NMDoseInfo    which decider, model, limit and models file (sha256) produced the numbers
%   A target's columns, stop burst and baseline are cleared on this decider's first call of a firing (the target's first
%   burst, or, if the decider is switched in later, the first burst it sees: the StartTime differs from NMDoseStart), so a
%   target that is run again carries no old values. Select this decider before SONICATE: one switched in mid-firing starts
%   from the zero-volt bursts the controller has then, which is the firing's own baseline only for the first target of a press.
%
%   OPTIONS (all read from `parameters` on every burst; none needs to exist)
%       NMmaxDose        inf     stop the target (voltage 0 and status 4, the controller's own way, as NMmaxHsum does) after
%                                the burst that brings the dose to this value or above. The burst that reaches it is
%                                delivered: the dose can overshoot by one burst. Not applied, with a message, while the
%                                acquisition settings are not validated, while the dose is unavailable, or after an error here.
%       NMDoseModel      (the file's first model, BubbleBeat)   'M3a' | 'M2': which delivery model the prediction comes from
%                                (integration-spec.md section 3). BubbleBeat is EXPLORATORY (fit on Mice 1-8, leave-one-mouse-
%                                out only) and reads the lab decider's NMCavH2 / NMCavWB; M3a and M2 are dose-only
%       NMDosePrintEvery 10      print a line every n-th burst and at the last burst of a target (0: print nothing)
%       NMDoseBaseDecider 'ScopeTool_Decider'   the decider to wrap
%
%   WHAT IT DOES NOT DO
%   It does not touch graphics, files or the controller's GUI. Any error in this file switches it off for the rest of the
%   session with one warning, and the voltage stays the lab decider's; an error INSIDE the lab decider is not caught (as
%   before). Reset after fixing the cause with:  clear ScopeTool_Decider_Dose
%
%   STATUS  BubbleBeat (the default) is exploratory; M3a and M2 are dose-only models tested on 2 mice, scored once. The
%   prediction is information, not a controller input: no model's number reaches the voltage or the dose stop. The dose stop is
%   a new, unvalidated rule: it has been replayed against saved sessions (matlab/run_checks.m) but never run on a live
%   system. It ends sonications early; use it only after the lab has reviewed it. Spec: docs/newscopetool-integration/.
%   Needs next to it: dose_update.m, predict_delivery_core.m, bubble_update.m, predict_bubble_core.m, delivery_guard.m,
%   delivery_text.m, load_delivery_models.m, delivery_models.json (scripts/install_newscopetool_readout.py copies them).

global parameters
persistent S
if nargin == 0                                           % warm-up: call it from your script before SONICATE
    newVoltage = [];
    S = init_();
    ready_(S);
    return
end
base = 'ScopeTool_Decider';
if isfield(parameters, 'NMDoseBaseDecider') && ischar(parameters.NMDoseBaseDecider) && ~isempty(parameters.NMDoseBaseDecider)
    base = parameters.NMDoseBaseDecider;
end
if strcmp(base, mfilename)
    error('ScopeTool_Decider_Dose:base', 'NMDoseBaseDecider cannot be ScopeTool_Decider_Dose itself');
end

newVoltage = feval(base, bigindx, curindx);              % the lab's decision, untouched

if isempty(S)
    t0 = tic;
    S = init_();
    fprintf('Dose readout started inside burst %d (%.0f ms; call ScopeTool_Decider_Dose before SONICATE to do this earlier)\n', curindx, 1e3 * toc(t0));
end
if S.disabled, return; end
try
    [newVoltage, S] = dose_stage_(S, newVoltage, bigindx, curindx);
catch ME
    S.disabled = true;
    say_('ScopeTool_Decider_Dose:off', sprintf(['Dose readout switched off for this session: %s (%s). The voltage is the lab ' ...
         'decider''s. After fixing the cause: clear ScopeTool_Decider_Dose'], ME.message, ME.identifier));
end
end

% ================================================================================================
function say_(id, msg)
% A warning, or, when warnings are off, the same text in red on the command window: NewScopeToolStart turns every warning
% off for the session (`warning off`), and these two messages must still reach the person at the scanner.
w = warning('query', id);
if strcmp(w.state, 'on')
    warning(id, '%s', msg);
else
    fprintf(2, 'Warning: %s\n', msg);
    lastwarn(msg, id);
end
end

function S = init_()
S = struct('disabled', false, 'models', [], 'sha', '', 'eng', dose_update('new'));
[m, msg, sha] = load_delivery_models();
if isempty(m)
    S.disabled = true;
    say_('ScopeTool_Decider_Dose:models', sprintf('Dose readout is off: models file: %s. The voltage is the lab decider''s.', msg));
    return
end
S.models = m;
S.sha = sha;
dn = first_dose_model_(m);                               % the file need not hold a dose-only model
try                                                      % pay MATLAB's first-call and tier-up costs now, not in a burst
    Pw = fake_p_();
    for k = 1:300
        e = dose_update('step', dose_update('new'), Pw, 3);
        d = dose_update('dose', e, 1);
        if ~isempty(dn), pw = predict_delivery_core(m, dn, d + 0.5); end
        delivery_guard(m, Pw, e, 1);
        dose_update('baseline', e, 1);
        if k == 1 && ~isempty(dn), delivery_text('pred', pw, {}, 3); end
    end
    if ~isempty(dn), predict_delivery_core(m, dn, [0.5 1 2]); end
catch
end
try                                                      % and BubbleBeat's features and lookup
    names = fieldnames(m.models);
    for q = 1:numel(names)
        if is_eta_(m, names{q})
            for k = 1:50
                F = bubble_update(Pw, 3, m.models.(names{q}));
                predict_bubble_core(m, names{q}, 0.8, F.shift(3), F.in_range(3));
            end
        end
    end
catch
end
end

function ready_(S)
global parameters
if S.disabled
    fprintf('Dose readout is OFF (see the warning above). The voltage is the lab decider''s.\n');
    return
end
lim = Inf; note = '';
if isstruct(parameters), [lim, note] = limit_(parameters); end
if isfinite(lim), stopmsg = sprintf('ARMED at dose %.2f', lim); else, stopmsg = 'off'; end
if ~isempty(note), stopmsg = [stopmsg ' (' note ')']; end
fprintf('Dose readout ready: models %s (sha256 %s). Voltage = the lab decider''s; dose stop %s.\n', ...
        S.models.created, S.sha(1:min(12, end)), stopmsg);
end

function P = fake_p_()
% a few bursts of made-up data, only to exercise the code paths once
f = 1.6e6 + 19.0735 * (0:99)';
P = struct('NMs', ones(100, 6), 'NMPREs', ones(100, 5), 'NMpresonication_N', 5, 'f', f, 'f_0', f(50) / 2, ...
           'Sub_Sonication_Index', [1 1 1 NaN NaN NaN], 'Burst_Number', [1 2 3 NaN NaN NaN], 'bigindex', 3, ...
           'NUMWBevents', 0, 'NBurstsForSonication', 6, 'NumberOfSubSonications', 1, ...
           'NMCavH2', [14 15 16 NaN NaN NaN], 'NMCavWB', [1 1.2 1.1 NaN NaN NaN], 'NMgoalsSSN', [15 17]);
end

function tf = is_eta_(m, name)
tf = isfield(m.models.(name), 'kind') && strcmp(m.models.(name).kind, 'eta');
end

function dn = first_dose_model_(m)
% the first dose-kind model of the file (M3a in the shipped one), '' when it holds only BubbleBeat-type models
dn = '';
names = fieldnames(m.models);
for q = 1:numel(names)
    if ~is_eta_(m, names{q}), dn = names{q}; return; end
end
end

% ================================================================================================
function [v, S] = dose_stage_(S, v, big, cur)
% All the work of this file. It reads `parameters` through the global, writes only the NMDose* fields, and returns the
% voltage (the lab decider's unless the dose stop fires) and the updated engine state.
global parameters
P = parameters;
n = numel(P.Sub_Sonication_Index);
if ~(isscalar(big) && isfinite(big) && big >= 1 && big <= n && big <= size(P.NMs, 2)), return; end
ssn = P.Sub_Sonication_Index(big);
if ~isfinite(ssn) || ssn < 1, return; end
ssn = round(ssn);
nb = P.NBurstsForSonication;
nss = max(P.NumberOfSubSonications, ssn);

% ---- the stored series, laid out like the controller's own --------------------------------------
if ~series_ok_(P, n)
    parameters.NMDose = nan(1, n);
    parameters.NMDeliveryQ = nan(5, n);
    parameters.NMDoseState = nan(1, n);
end
if ~isfield(P, 'NMDoseLevel') || numel(P.NMDoseLevel) ~= n, parameters.NMDoseLevel = nan(1, n); end
if ~isfield(P, 'NMDoseSync') || numel(P.NMDoseSync) ~= n, parameters.NMDoseSync = nan(1, n); end
if ~isfield(P, 'NMDoseStopBurst') || numel(P.NMDoseStopBurst) < nss
    old = zeros(1, 0);
    if isfield(P, 'NMDoseStopBurst'), old = P.NMDoseStopBurst; end
    parameters.NMDoseStopBurst = [old zeros(1, nss - numel(old))];
end
if ~records_ok_(P, nss)
    rb = nan(1, nss); rn = zeros(1, nss); rs = nan(1, nss);
    if isfield(P, 'NMDoseBaseline') && isnumeric(P.NMDoseBaseline)
        k = min(numel(P.NMDoseBaseline), nss); rb(1:k) = P.NMDoseBaseline(1:k);
        if isfield(P, 'NMDoseBaselineN') && isnumeric(P.NMDoseBaselineN)
            k = min(numel(P.NMDoseBaselineN), k); rn(1:k) = P.NMDoseBaselineN(1:k);
        end
        if isfield(P, 'NMDoseStart') && isnumeric(P.NMDoseStart)
            k = min(numel(P.NMDoseStart), k); rs(1:k) = P.NMDoseStart(1:k);
        end
    end
    parameters.NMDoseBaseline = rb;
    parameters.NMDoseBaselineN = rn;
    parameters.NMDoseStart = rs;
end

% ---- options -------------------------------------------------------------------------------------
[lim, limnote] = limit_(P);
names = fieldnames(S.models.models);
mname = names{1};                                        % the file's first model: BubbleBeat
if isfield(P, 'NMDoseModel') && ischar(P.NMDoseModel) && isfield(S.models.models, P.NMDoseModel), mname = P.NMDoseModel; end
every = 10;
if isfield(P, 'NMDosePrintEvery') && isnumeric(P.NMDosePrintEvery) && isscalar(P.NMDosePrintEvery), every = P.NMDosePrintEvery; end

% ---- first call of a firing: start its columns over -----------------------------------------------
% The target's first burst, or the first burst this decider sees of a firing it was switched in for: what is stored for the
% target belongs to an earlier firing (its StartTime is not the one stamped in NMDoseStart), so it is cleared.
st = dose_update('start', P, ssn);                      % when the controller started this firing; NaN if unknown
if cur == 1 || (isfinite(st) && ~(parameters.NMDoseStart(ssn) == st))
    blk = (ssn - 1) * nb + (1:nb);
    blk = blk(blk <= n);
    parameters.NMDose(blk) = NaN;
    parameters.NMDeliveryQ(:, blk) = NaN;
    parameters.NMDoseState(blk) = NaN;
    parameters.NMDoseLevel(blk) = NaN;
    parameters.NMDoseSync(blk) = NaN;
    parameters.NMDoseStopBurst(ssn) = 0;
    parameters.NMDoseBaseline(ssn) = NaN;               % this firing's baseline is fixed below, from what is current now
    parameters.NMDoseBaselineN(ssn) = 0;
    parameters.NMDoseStart(ssn) = st;                   % NaN when the controller did not record a StartTime
    parameters.NMDoseInfo = struct('decider', mfilename, 'model', mname, 'limit', lim, 'models_sha256', S.sha, ...
                                   'window_f0_hz', dose_update('f0', P));
    if isfinite(lim)
        fprintf('Dose stop ARMED for SSN %d: the target ends after the burst that reaches dose %.2f\n', ssn, lim);
    elseif ~isempty(limnote)
        fprintf('%s\n', limnote);
    end
end

% ---- the dose and the lookup ----------------------------------------------------------------------
P = parameters;                                          % with this target's cleared record, if it just started
S.eng = dose_update('step', S.eng, P, big);
[d, nseen] = dose_update('dose', S.eng, ssn);
[Bk, nbk] = dose_update('baseline', S.eng, ssn);
if isfinite(Bk) && Bk > 0
    parameters.NMDoseBaseline(ssn) = Bk;
    parameters.NMDoseBaselineN(ssn) = nbk;
end
probs = delivery_guard(S.models, P, S.eng, ssn);
lv = NaN; sy = NaN; terms = '';
if is_eta_(S.models, mname)                              % BubbleBeat: dose plus its level and sync terms at this burst
    F = bubble_update(P, big, S.models.models.(mname));
    probs = [probs, F.problems];
    if F.pos(big) >= 10 && F.n_valid(big) == 0
        probs{end+1} = sprintf('no finite harmonic/wideband level in the %d bursts of this target so far', F.pos(big));
    end
    p = predict_bubble_core(S.models, mname, d, F.shift(big), F.in_range(big));
    if F.level_on(big), lv = F.level(big); end
    if F.sync_on(big), sy = F.sync(big); end
    terms = sprintf(' | level %s, sync %s', num_or_off_(lv), num_or_off_(sy));
else
    p = predict_delivery_core(S.models, mname, d);
end
state = 0;
if ~isempty(probs)
    state = 4;
elseif strcmp(p.status, 'ok')
    state = 1;
elseif strcmp(p.status, 'below_range')
    state = 2;
elseif strcmp(p.status, 'above_range')
    state = 3;
elseif strcmp(p.status, 'out_of_range')
    state = 5;
end
q = nan(5, 1);
if state == 1, q = p.q(:); end
parameters.NMDose(big) = d;
parameters.NMDeliveryQ(:, big) = q;
parameters.NMDoseState(big) = state;
parameters.NMDoseLevel(big) = lv;
parameters.NMDoseSync(big) = sy;

% ---- the opt-in stop ------------------------------------------------------------------------------
stopped = false;
if isfinite(lim)
    if ~isempty(probs)
        if cur == 1 || rem(cur, 25) == 0
            fprintf('Dose stop NOT applied (SSN %d burst %d): %s\n', ssn, cur, strjoin(probs, '; '));
        end
    elseif isfinite(d) && d >= lim
        stopped = true;
        v = 0;
        parameters.status = 4;
        parameters.NMDoseStopBurst(ssn) = cur;
        fprintf('Dose %.2f reached the limit %.2f: voltage off, SSN %d ended at burst %d\n', d, lim, ssn, cur);
    end
end

% ---- the line on the command window ---------------------------------------------------------------
if every > 0 && (rem(cur, every) == 0 || cur == nb) && ~stopped
    ds = '--';
    if isfinite(d), ds = sprintf('%.2f', d); end
    fprintf('Dose  SSN %d burst %d: %s | if stopped now: %s%s\n', ssn, cur, ds, delivery_text('pred', p, probs, nseen), terms);
end
end

function s = num_or_off_(x)
if isfinite(x), s = sprintf('%+.2f', round(x, 2) + 0); else, s = 'off'; end   % + 0: no '-0.00'
end

function ok = records_ok_(P, nss)
ok = isfield(P, 'NMDoseBaseline') && isfield(P, 'NMDoseBaselineN') && isfield(P, 'NMDoseStart') && isnumeric(P.NMDoseBaseline) && ...
     isnumeric(P.NMDoseBaselineN) && isnumeric(P.NMDoseStart) && numel(P.NMDoseBaseline) >= nss && ...
     numel(P.NMDoseBaselineN) == numel(P.NMDoseBaseline) && numel(P.NMDoseStart) == numel(P.NMDoseBaseline);
end

function ok = series_ok_(P, n)
ok = isfield(P, 'NMDose') && isfield(P, 'NMDeliveryQ') && isfield(P, 'NMDoseState') && numel(P.NMDose) == n && ...
     numel(P.NMDoseState) == n && isequal(size(P.NMDeliveryQ), [5 n]);
end

function [lim, note] = limit_(P)
% parameters.NMmaxDose: a positive finite number arms the dose stop; absent, Inf or NaN leave it off. Anything else leaves it
% off too and says so (a zero or negative limit would end every target at once, and a typo should not do that).
lim = Inf; note = '';
if ~isfield(P, 'NMmaxDose'), return; end
x = P.NMmaxDose;
if isnumeric(x) && isscalar(x) && isreal(x) && isfinite(x) && x > 0
    lim = double(x);
elseif isnumeric(x) && isscalar(x) && (isnan(x) || x == Inf)
    return
else
    note = 'NMmaxDose is not a positive number: dose stop OFF';
end
end
