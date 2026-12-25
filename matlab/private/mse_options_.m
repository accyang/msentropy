function opt = mse_options_(args)
%MSE_OPTIONS_  Parse the name-value options of MSENTROPY and SPEN.

%   msentropy toolbox 2.0.0 (2026-12-25).  Licence: see the LICENSE file.

opt.normalize = true;
opt.inclusive = false;

if mod(numel(args), 2) ~= 0
    error('msentropy:input', 'Options must be given as name-value pairs.');
end
for i = 1:2:numel(args)
    name = args{i};
    if ~(ischar(name) || (isstring(name) && isscalar(name)))
        error('msentropy:input', 'Option names must be text.');
    end
    switch lower(char(name))
        case 'normalize'
            opt.normalize = local_tf(args{i + 1}, 'Normalize');
        case 'inclusive'
            opt.inclusive = local_tf(args{i + 1}, 'Inclusive');
        otherwise
            error('msentropy:input', ...
                'Unknown option "%s". The options are ''Normalize'' and ''Inclusive''.', ...
                char(name));
    end
end
end

function v = local_tf(val, name)
if ~isscalar(val) || ~(islogical(val) || (isnumeric(val) && (val == 0 || val == 1)))
    error('msentropy:input', '%s must be true or false.', name);
end
v = logical(val);
end
