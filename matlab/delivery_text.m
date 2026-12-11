function s = delivery_text(kind, varargin)
%DELIVERY_TEXT  The words the delivery readout uses for a prediction. Shared by the pop-up window and the decider.
%
%   s = delivery_text('pred', p, probs, n)   "8.4% GFP+  (50%: 2.4-19%, 90%: 0.1-43%)", or why there is no number
%   s = delivery_text('band', p)             "8.4%  (0.1-43%)", the table form ('' unless p.status is 'ok')
%   s = delivery_text('num', x)              a percentage with the readout's rounding (one decimal below 9.5)
%
%   p: out of predict_delivery_core or predict_bubble_core for ONE dose; probs: out of delivery_guard ({} when the settings are validated);
%   n: bursts seen for the target (only changes the wording when there is no dose). Pure function.

switch lower(kind)
    case 'num'
        s = num_(varargin{1});
    case 'pred'
        s = pred_(varargin{:});
    case 'band'
        p = varargin{1};
        s = '';
        if strcmp(p.status, 'ok')
            q = 100 * p.q;
            s = sprintf('%s%%  (%s-%s%%)', num_(q(3)), num_(q(1)), num_(q(5)));
        end
    otherwise
        error('delivery_text:kind', 'unknown kind %s', kind);
end
end

function s = num_(x)
if x >= 9.5, s = sprintf('%.0f', x); else, s = sprintf('%.1f', x); end
end

function s = pred_(p, probs, n)
if ~isempty(probs)
    s = 'not validated for these acquisition settings';
    return
end
switch p.status
    case 'ok'
        q = 100 * p.q;
        s = sprintf('%s%% GFP+  (50%%: %s-%s%%, 90%%: %s-%s%%)', num_(q(3)), num_(q(2)), num_(q(4)), num_(q(1)), num_(q(5)));
    case 'below_range'
        s = 'outside the range the models were fit on (dose too low)';
    case 'above_range'
        s = 'outside the range the models were fit on (dose too high)';
    case 'out_of_range'
        s = 'outside the range the model was fit on (harmonic/wideband terms)';
    otherwise
        if n > 0, s = 'no dose yet (no usable baseline)'; else, s = 'no dose yet'; end
end
end
