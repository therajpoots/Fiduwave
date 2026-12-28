//! Language-level tests for the MATLAB-compatible interpreter: grammar, indexing,
//! cells and structs, function handles, control flow, errors, built-in values and
//! the plot model. Expected values are worked out by hand or follow the documented behaviour of
//! MATLAB; MATLAB itself was not run.

use fiduwave_mlang::{Interp, Value};

fn run(src: &str) -> Interp {
    let mut interp = Interp::new();
    if let Err(e) = interp.run(src) {
        panic!("script failed: {} (line {:?})\n{}", e.message, e.line, src);
    }
    interp
}

fn num(interp: &Interp, name: &str) -> f64 {
    interp.get_var(name).unwrap_or_else(|| panic!("no variable {name}")).to_f64().unwrap()
}

fn vec(interp: &Interp, name: &str) -> Vec<f64> {
    interp.get_var(name).unwrap_or_else(|| panic!("no variable {name}")).to_vec().unwrap()
}

fn text_of(interp: &Interp, name: &str) -> String {
    interp.get_var(name).unwrap_or_else(|| panic!("no variable {name}")).to_text().unwrap()
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * (1.0 + b.abs())
}

#[test]
fn arithmetic_precedence_and_ranges() {
    let i = run("a = 2 + 3 * 4; b = -2 ^ 2; c = 2 ^ -1; d = 1:5; e = 10:-3:1; f = sum(d .^ 2); g = [1 2; 3 4] * [5; 6]; h = 2 ^ 3 ^ 2;");
    assert_eq!(num(&i, "a"), 14.0);
    assert_eq!(num(&i, "b"), -4.0);
    assert_eq!(num(&i, "c"), 0.5);
    assert_eq!(vec(&i, "d"), vec![1.0, 2.0, 3.0, 4.0, 5.0]);
    assert_eq!(vec(&i, "e"), vec![10.0, 7.0, 4.0, 1.0]);
    assert_eq!(num(&i, "f"), 55.0);
    assert_eq!(vec(&i, "g"), vec![17.0, 39.0]);
    assert_eq!(num(&i, "h"), 64.0);
}

#[test]
fn matrix_literals_transpose_and_strings() {
    let i = run("m = [1 2 3; 4 5 6]; t = m'; s = size(t); n = numel(m); r = m(2, :); c = m(:, 2)'; w = [1 -2]; v = [1 - 2]; q = [m(1,1) -1];");
    assert_eq!(vec(&i, "s"), vec![3.0, 2.0]);
    assert_eq!(num(&i, "n"), 6.0);
    assert_eq!(vec(&i, "r"), vec![4.0, 5.0, 6.0]);
    assert_eq!(vec(&i, "c"), vec![2.0, 5.0]);
    assert_eq!(vec(&i, "w"), vec![1.0, -2.0]);
    assert_eq!(vec(&i, "v"), vec![-1.0]);
    assert_eq!(vec(&i, "q"), vec![1.0, -1.0]);
    let i = run("a = 'it''s'; b = \"double\"; c = [a ' ' b]; d = length(c); e = a'; f = double('A');");
    assert_eq!(text_of(&i, "c"), "it's double");
    assert_eq!(num(&i, "d"), 11.0);
    assert_eq!(num(&i, "f"), 65.0);
    assert_eq!(i.get_var("e").unwrap().size(), (4, 1));
}

#[test]
fn indexing_growth_deletion_and_end() {
    let i = run(
        "x = zeros(1, 3); x(5) = 7; y = x(end); x(end + 1) = 9; n = numel(x); x([1 2]) = []; m = numel(x); a = magic(4); b = a(end, end); c = a(2:3, [1 end]); d = a(a > 12)'; L = a(:)'; a(:, 2) = []; s = size(a);",
    );
    assert_eq!(num(&i, "y"), 7.0);
    assert_eq!(num(&i, "n"), 6.0);
    assert_eq!(num(&i, "m"), 4.0);
    assert_eq!(num(&i, "b"), 1.0);
    assert_eq!(vec(&i, "c"), vec![5.0, 9.0, 8.0, 12.0]);
    assert_eq!(vec(&i, "d"), vec![16.0, 14.0, 15.0, 13.0]);
    assert_eq!(vec(&i, "L").len(), 16);
    assert_eq!(vec(&i, "s"), vec![4.0, 3.0]);
    let i = run("v = 1:10; w = v(end:-1:end-2); v(v > 8) = 0; z = sum(v); b = logical([1 0 1]); u = [5 6 7]; k = u(b);");
    assert_eq!(vec(&i, "w"), vec![10.0, 9.0, 8.0]);
    assert_eq!(num(&i, "z"), 36.0);
    assert_eq!(vec(&i, "k"), vec![5.0, 7.0]);
}

#[test]
fn cells_structs_and_dynamic_fields() {
    let i = run(
        "c = {1, 'two', [3 4 5]}; a = c{3}(2); n = numel(c); d = c(2); cls = class(d); c{end + 1} = 6; m = numel(c); s.name = 'ecg'; s.fs = 250; s.meta.unit = 'mV'; f = s.meta.unit; fn = 'fs'; g = s.(fn); names = fieldnames(s); k = numel(names); t = struct('a', 1, 'b', 'x'); has = isfield(t, 'b'); t = rmfield(t, 'a'); has2 = isfield(t, 'a');",
    );
    assert_eq!(num(&i, "a"), 4.0);
    assert_eq!(num(&i, "n"), 3.0);
    assert_eq!(text_of(&i, "cls"), "cell");
    assert_eq!(num(&i, "m"), 4.0);
    assert_eq!(text_of(&i, "f"), "mV");
    assert_eq!(num(&i, "g"), 250.0);
    assert_eq!(num(&i, "k"), 3.0);
    assert!(i.get_var("has").unwrap().is_true());
    assert!(!i.get_var("has2").unwrap().is_true());
    let i = run(
        "c = cell(2, 2); c{1, 2} = 'x'; e = isempty(c{1, 1}); vals = cellfun(@numel, {1:3, 'ab', {}}); strs = cellfun(@(s) upper(s), {'a', 'b'}, 'UniformOutput', false); j = strjoin(strs, '-'); [p, q] = deal(1, 2);",
    );
    assert!(i.get_var("e").unwrap().is_true());
    assert_eq!(vec(&i, "vals"), vec![3.0, 2.0, 0.0]);
    assert_eq!(text_of(&i, "j"), "A-B");
    assert_eq!(num(&i, "p"), 1.0);
    assert_eq!(num(&i, "q"), 2.0);
}

#[test]
fn control_flow_and_functions() {
    let src = "
total = 0;
for k = 1:10
    if mod(k, 2) == 0
        continue
    elseif k > 7
        break
    end
    total = total + k;
end
n = 0;
while true
    n = n + 1;
    if n >= 5, break; end
end
switch 'abc'
    case {'x', 'abc'}
        s = 1;
    otherwise
        s = 2;
end
switch 3
    case 1
        w = 'one';
    case {2, 3}
        w = 'two or three';
end
r = fact(5);
[q, rem_] = divide(17, 5);
g = @(x) x .^ 2 + 1;
h = g(3);
scale = 10;
f = @(x) x * scale;
scale = 20;
v = f(2);
m = arrayfun(@(k) k * 2, 1:3);
acc = 0;
for col = [1 2; 3 4]
    acc = acc + sum(col);
end
function y = fact(n)
    if n <= 1
        y = 1;
    else
        y = n * fact(n - 1);
    end
end
function [q, r] = divide(a, b)
    q = floor(a / b);
    r = mod(a, b);
end
";
    let i = run(src);
    assert_eq!(num(&i, "total"), 16.0);
    assert_eq!(num(&i, "n"), 5.0);
    assert_eq!(num(&i, "s"), 1.0);
    assert_eq!(text_of(&i, "w"), "two or three");
    assert_eq!(num(&i, "r"), 120.0);
    assert_eq!(num(&i, "q"), 3.0);
    assert_eq!(num(&i, "rem_"), 2.0);
    assert_eq!(num(&i, "h"), 10.0);
    assert_eq!(num(&i, "v"), 20.0);
    assert_eq!(vec(&i, "m"), vec![2.0, 4.0, 6.0]);
    assert_eq!(num(&i, "acc"), 10.0);
}

#[test]
fn varargs_nargin_and_handles() {
    let src = "
function out = count_args(varargin)
    out = nargin;
end
function varargout = spread(v)
    for k = 1:nargout
        varargout{k} = v(k);
    end
end
a = count_args(1, 2, 3);
[x, y, z] = spread([7 8 9]);
fh = @sin;
b = fh(0);
c = feval(@plus, 2, 3);
d = func2str(@(t) t + 1);
e = str2func('cos');
f = e(0);
";
    let i = run(src);
    assert_eq!(num(&i, "a"), 3.0);
    assert_eq!((num(&i, "x"), num(&i, "y"), num(&i, "z")), (7.0, 8.0, 9.0));
    assert_eq!(num(&i, "b"), 0.0);
    assert_eq!(num(&i, "c"), 5.0);
    assert_eq!(text_of(&i, "d"), "@(t)t+1");
    assert_eq!(num(&i, "f"), 1.0);
}

#[test]
fn errors_try_catch_and_messages() {
    let i = run("try; error('my:id', 'Value %d is bad', 3); catch err; msg = err.message; id = err.identifier; end; ok = 1;");
    assert_eq!(text_of(&i, "msg"), "Value 3 is bad");
    assert_eq!(text_of(&i, "id"), "my:id");
    assert_eq!(num(&i, "ok"), 1.0);
    let mut interp = Interp::new();
    let err = interp.run("x = [1 2 3];\ny = x(5);").unwrap_err();
    assert_eq!(err.line, Some(2));
    assert!(err.message.contains("exceeds"), "{}", err.message);
    let err = interp.run("undefined_thing + 1").unwrap_err();
    assert!(err.message.contains("Unrecognized"), "{}", err.message);
    let err = interp.run("[1 2] + [1 2 3]").unwrap_err();
    assert!(err.message.contains("incompatible") || err.message.contains("dimensions"), "{}", err.message);
}

#[test]
fn output_formatting_matches_matlab() {
    let mut interp = Interp::new();
    interp.run("x = 3").unwrap();
    assert_eq!(interp.take_output(), "\nx =\n\n     3\n\n");
    interp.run("y = [1.5 2.25]").unwrap();
    assert_eq!(interp.take_output(), "\ny =\n\n    1.5000    2.2500\n\n");
    interp.run("s = 'hi'").unwrap();
    assert_eq!(interp.take_output(), "\ns =\n\n    'hi'\n\n");
    interp.run("disp(pi); fprintf('%5.2f|%d\\n', pi, 4); a = num2str(pi, 8); b = sprintf('%g', 1e-5); c = mat2str([1 2; 3 4]);").unwrap();
    assert_eq!(interp.take_output(), "    3.1416\n 3.14|4\n");
    assert_eq!(text_of(&interp, "a"), "3.1415927");
    assert_eq!(text_of(&interp, "b"), "1e-05");
    assert_eq!(text_of(&interp, "c"), "[1 2;3 4]");
    interp.run("z = 1 + 2i; w = abs(z); v = int32(7) / int32(2); q = true + true;").unwrap();
    assert!(close(num(&interp, "w"), 5f64.sqrt(), 1e-12));
    assert_eq!(num(&interp, "v"), 4.0);
    assert_eq!(num(&interp, "q"), 2.0);
}

#[test]
fn builtin_numeric_values() {
    let i = run("
a = mean([1 2 3 4]);
b = std([2 4 4 4 5 5 7 9]);
c = median([3 1 2]);
[mx, ix] = max([4 9 2]);
d = cumsum(1:4);
e = linspace(0, 1, 5);
f = round(2.5);
g = fix(-2.7);
h = rem(-7, 3);
k = mod(-7, 3);
l = prod([1 2 3 4]);
m = any([0 0 1]);
n = all([1 1 0]);
o = find([0 3 0 5]);
p = sort([3 1 2], 'descend');
q = fliplr(1:3);
r = repmat([1 2], 1, 2);
s = reshape(1:6, 2, 3);
s2 = s(2, 3);
t = det([1 2; 3 4]);
u = inv([2 0; 0 4]);
v = [1 2; 3 4] \\ [5; 6];
w = norm([3 4]);
x = polyval(polyfit([1 2 3], [2 4 6], 1), 4);
y = roots([1 -3 2]);
z = trapz([0 1 2], [0 1 4]);
aa = interp1([1 2 3], [10 20 30], 2.5);
bb = numel(unique([3 1 3 2]));
cc = isempty([]);
dd = strcmp('a', 'a');
ee = str2double('2.5e3');
ff = floor(log10(1000));
gg = nnz([1 0 2]);
hh = diff([1 4 9]);
ii = dot([1 2 3], [4 5 6]);
jj = cross([1 0 0], [0 1 0]);
kk = kron([1 2], [1; 1]);
ll = trace(magic(3));
mm = rank(magic(4));
nn = var([1 2 3 4], 1);
");
    assert_eq!(num(&i, "a"), 2.5);
    assert!(close(num(&i, "b"), 2.138089935299395, 1e-12));
    assert_eq!(num(&i, "c"), 2.0);
    assert_eq!((num(&i, "mx"), num(&i, "ix")), (9.0, 2.0));
    assert_eq!(vec(&i, "d"), vec![1.0, 3.0, 6.0, 10.0]);
    assert_eq!(vec(&i, "e"), vec![0.0, 0.25, 0.5, 0.75, 1.0]);
    assert_eq!(num(&i, "f"), 3.0);
    assert_eq!(num(&i, "g"), -2.0);
    assert_eq!(num(&i, "h"), -1.0);
    assert_eq!(num(&i, "k"), 2.0);
    assert_eq!(num(&i, "l"), 24.0);
    assert!(i.get_var("m").unwrap().is_true());
    assert!(!i.get_var("n").unwrap().is_true());
    assert_eq!(vec(&i, "o"), vec![2.0, 4.0]);
    assert_eq!(vec(&i, "p"), vec![3.0, 2.0, 1.0]);
    assert_eq!(vec(&i, "q"), vec![3.0, 2.0, 1.0]);
    assert_eq!(vec(&i, "r"), vec![1.0, 2.0, 1.0, 2.0]);
    assert_eq!(num(&i, "s2"), 6.0);
    assert!(close(num(&i, "t"), -2.0, 1e-12));
    assert_eq!(vec(&i, "u"), vec![0.5, 0.0, 0.0, 0.25]);
    assert!(close(vec(&i, "v")[0], -4.0, 1e-9) && close(vec(&i, "v")[1], 4.5, 1e-9));
    assert_eq!(num(&i, "w"), 5.0);
    assert!(close(num(&i, "x"), 8.0, 1e-9));
    let mut y = vec(&i, "y");
    y.sort_by(|a, b| a.total_cmp(b));
    assert!(close(y[0], 1.0, 1e-9) && close(y[1], 2.0, 1e-9));
    assert_eq!(num(&i, "z"), 3.0);
    assert_eq!(num(&i, "aa"), 25.0);
    assert_eq!(num(&i, "bb"), 3.0);
    assert!(i.get_var("cc").unwrap().is_true());
    assert!(i.get_var("dd").unwrap().is_true());
    assert_eq!(num(&i, "ee"), 2500.0);
    assert_eq!(num(&i, "ff"), 3.0);
    assert_eq!(num(&i, "gg"), 2.0);
    assert_eq!(vec(&i, "hh"), vec![3.0, 5.0]);
    assert_eq!(num(&i, "ii"), 32.0);
    assert_eq!(vec(&i, "jj"), vec![0.0, 0.0, 1.0]);
    assert_eq!(vec(&i, "kk"), vec![1.0, 1.0, 2.0, 2.0]);
    assert_eq!(num(&i, "ll"), 15.0);
    assert_eq!(num(&i, "mm"), 3.0);
    assert_eq!(num(&i, "nn"), 1.25);
}

#[test]
fn strings_and_regular_expressions() {
    let i = run("
a = upper('abc');
b = strrep('a-b-c', '-', '+');
c = strsplit('1,2,3', ',');
n = numel(c);
d = strtrim('  x  ');
e = regexprep('abc123', '\\d+', '#');
[tok] = regexp('fs=250', '(\\w+)=(\\d+)', 'tokens');
f = tok{1}{2};
g = contains('hello world', 'wor');
h = startsWith('hello', 'he');
k = num2str([1 2 3]);
l = sprintf('%d,', [1 2 3]);
m = lower('ABC');
o = strjoin({'a', 'b'}, ', ');
p = fliplr('abc');
q = strcat('a', 'b', 'c');
r = isspace('a b');
s = str2num('[1 2 3]');
t = dec2bin(5);
u = bin2dec('101');
v = strfind('abcabc', 'bc');
w = regexp('a1b22c333', '\\d+', 'match');
x = numel(w);
y = blanks(3);
z = numel(y);
");
    assert_eq!(text_of(&i, "a"), "ABC");
    assert_eq!(text_of(&i, "b"), "a+b+c");
    assert_eq!(num(&i, "n"), 3.0);
    assert_eq!(text_of(&i, "d"), "x");
    assert_eq!(text_of(&i, "e"), "abc#");
    assert_eq!(text_of(&i, "f"), "250");
    assert!(i.get_var("g").unwrap().is_true());
    assert!(i.get_var("h").unwrap().is_true());
    assert_eq!(text_of(&i, "k"), "1  2  3");
    assert_eq!(text_of(&i, "l"), "1,2,3,");
    assert_eq!(text_of(&i, "m"), "abc");
    assert_eq!(text_of(&i, "o"), "a, b");
    assert_eq!(text_of(&i, "p"), "cba");
    assert_eq!(text_of(&i, "q"), "abc");
    assert_eq!(vec(&i, "r"), vec![0.0, 1.0, 0.0]);
    assert_eq!(vec(&i, "s"), vec![1.0, 2.0, 3.0]);
    assert_eq!(text_of(&i, "t"), "101");
    assert_eq!(num(&i, "u"), 5.0);
    assert_eq!(vec(&i, "v"), vec![2.0, 5.0]);
    assert_eq!(num(&i, "x"), 3.0);
    assert_eq!(num(&i, "z"), 3.0);
}

#[test]
fn signal_functions_agree_with_engine_values() {
    let i = run("
fs = 100;
t = (0:fs-1) / fs;
x = sin(2*pi*5*t);
X = abs(fft(x));
[~, k] = max(X(1:50));
[b, a] = butter(2, 0.2);
y = filtfilt(b, a, x);
ratio = rms(y) / rms(x);
[pxx, f] = pwelch(x, [], [], [], fs);
[~, kf] = max(pxx);
fpk = f(kf);
h = hilbert(x);
env = abs(h);
envm = mean(env(10:90));
[pks, locs] = findpeaks(x);
npk = numel(pks);
w = hamming(5)';
c = xcorr([1 2 3], [1 2 3]);
mc = max(c);
d = decimate(x, 2);
nd = numel(d);
r = resample(x, 3, 2);
nr = numel(r);
[c1, l1] = wavedec(x, 3, 'db4');
nc = l1(end);
cfs = numel(c1);
");
    assert_eq!(num(&i, "k"), 6.0);
    // |H(5 Hz)|^2 for a second-order Butterworth with a 10 Hz cutoff is 1 / (1 + 0.5^4) = 0.941
    assert!(close(num(&i, "ratio"), 0.941, 0.01), "ratio {}", num(&i, "ratio"));
    assert!(close(num(&i, "fpk"), 5.0, 0.2), "fpk {}", num(&i, "fpk"));
    assert!(close(num(&i, "envm"), 1.0, 0.05), "envm {}", num(&i, "envm"));
    assert_eq!(num(&i, "npk"), 5.0);
    assert!(close(vec(&i, "w")[2], 1.0, 1e-12));
    assert_eq!(num(&i, "mc"), 14.0);
    assert_eq!(num(&i, "nd"), 50.0);
    assert_eq!(num(&i, "nr"), 150.0);
    assert_eq!(num(&i, "nc"), 100.0);
    assert!(num(&i, "cfs") > 100.0);
}

#[test]
fn statistics_values() {
    let i = run("
x = [2 4 4 4 5 5 7 9];
p = prctile(x, 50);
q = quantile(x, 0.25);
z = zscore(x);
zs = sum(z);
s = skewness(x);
kk = kurtosis(x);
[h, pv] = ttest(x - 5);
r = corrcoef([1 2 3 4], [2 4 6 8.5]);
rr = r(1, 2);
n = normcdf(0);
ni = norminv(0.975);
e = expcdf(1, 1);
");
    assert_eq!(num(&i, "p"), 4.5);
    assert_eq!(num(&i, "q"), 4.0);
    assert!(num(&i, "zs").abs() < 1e-12);
    assert!(close(num(&i, "s"), 0.65625, 1e-9), "skewness {}", num(&i, "s"));
    assert!(close(num(&i, "kk"), 2.78125, 1e-9), "kurtosis {}", num(&i, "kk"));
    assert_eq!(num(&i, "h"), 0.0);
    assert!(num(&i, "pv") > 0.5);
    assert!(num(&i, "rr") > 0.99);
    assert_eq!(num(&i, "n"), 0.5);
    assert!(close(num(&i, "ni"), 1.959963984540054, 1e-9));
    assert!(close(num(&i, "e"), 1.0 - (-1f64).exp(), 1e-12));
}

#[test]
fn plot_model_records_figures() {
    let mut interp = Interp::new();
    interp
        .run(
            "
t = 0:0.01:1;
figure;
subplot(2, 1, 1);
plot(t, sin(2*pi*t), 'r--', 'LineWidth', 2);
hold on;
plot(t, cos(2*pi*t));
title('Waves'); xlabel('Time (s)'); ylabel('Amplitude'); legend('sin', 'cos'); grid on;
subplot(2, 1, 2);
stem(1:5, [1 2 3 2 1]);
figure;
imagesc(magic(4)); colorbar; colormap('hot');
figure;
[X, Y] = meshgrid(-1:0.5:1);
surf(X, Y, X .* Y);
view(30, 40);
",
        )
        .unwrap();
    assert_eq!(interp.plots.figures.len(), 3);
    let fig1 = &interp.plots.figures[0];
    assert_eq!(fig1.axes.len(), 2);
    let ax = &fig1.axes[0];
    assert_eq!(ax.series.len(), 2);
    assert_eq!(ax.series[0].color, Some([255, 0, 0]));
    assert_eq!(ax.series[0].line, "dashed");
    assert_eq!(ax.series[0].width, 2.0);
    assert_eq!(ax.title, "Waves");
    assert_eq!(ax.xlabel, "Time (s)");
    assert_eq!(ax.legend.as_deref(), Some(&["sin".to_string(), "cos".to_string()][..]));
    assert!(ax.grid);
    assert_eq!(fig1.axes[1].series[0].kind, fiduwave_mlang::SeriesKindDoc::Stem);
    let fig2 = &interp.plots.figures[1];
    let img = fig2.axes[0].image.as_ref().expect("image");
    assert_eq!((img.rows, img.cols), (4, 4));
    assert!(fig2.axes[0].colorbar);
    assert_eq!(fig2.axes[0].colormap, "hot");
    let fig3 = &interp.plots.figures[2];
    assert!(fig3.axes[0].surface.is_some());
    assert_eq!(fig3.axes[0].view, Some((30.0, 40.0)));
    interp.run("close all").unwrap();
    assert!(interp.plots.figures.is_empty());
}

#[test]
fn workspace_commands_and_help() {
    let mut interp = Interp::new();
    interp.run("a = 1; b = 'x'; clear a; e1 = exist('a'); e2 = exist('b'); whos_out = evalc('whos');").unwrap();
    assert_eq!(num(&interp, "e1"), 0.0);
    assert_eq!(num(&interp, "e2"), 1.0);
    assert!(text_of(&interp, "whos_out").contains("b"));
    assert!(interp.is_function("pwelch"));
    assert!(interp.help_for("butter").unwrap().contains("Butterworth"));
    assert!(fiduwave_mlang::builtin_count() > 450, "{}", fiduwave_mlang::builtin_count());
    let names: Vec<String> = interp.variables().into_iter().map(|(n, _)| n).collect();
    assert!(names.contains(&"b".to_string()));
    assert!(matches!(interp.get_var("b"), Some(Value::Str(_))));
}

#[test]
fn cancel_stops_a_long_loop() {
    use std::sync::Arc;
    use std::sync::atomic::{AtomicBool, Ordering};
    let mut interp = Interp::new();
    let flag = Arc::new(AtomicBool::new(true));
    interp.set_cancel(flag.clone());
    let err = interp.run("k = 0; while true; k = k + 1; end").unwrap_err();
    assert!(err.message.contains("terminated"), "{}", err.message);
    flag.store(false, Ordering::SeqCst);
    interp.run("k = 1;").unwrap();
}

/// Conversions between filter forms give back the same filter for every design family and order.
#[test]
fn filter_conversions_round_trip() {
    let i = run(r#"
        worst = 0; worst2 = 0; delay = 0; n = 0;
        w = linspace(0.05, 3.0, 60);
        for order = 1:8
          for band = 1:3
            for family = 1:4
              if band == 1, wn = 0.2; kind = 'low'; elseif band == 2, wn = 0.3; kind = 'high'; else, wn = [0.2 0.45]; kind = 'bandpass'; end
              if band == 3 && order > 5, continue; end
              switch family
                case 1, [b, a] = butter(order, wn, kind);
                case 2, [b, a] = cheby1(order, 1, wn, kind);
                case 3, [b, a] = cheby2(order, 40, wn, kind);
                case 4, [b, a] = ellip(order, 1, 40, wn, kind);
              end
              h = polyval(b, exp(1i * w)) ./ polyval(a, exp(1i * w));
              [sos, g] = tf2sos(b, a);
              [b2, a2] = sos2tf(sos, g);
              h2 = polyval(b2, exp(1i * w)) ./ polyval(a2, exp(1i * w));
              worst = max(worst, max(abs(h2 - h)));
              one = tf2sos(b, a);
              [b3, a3] = sos2tf(one);
              h3 = polyval(b3, exp(1i * w)) ./ polyval(a3, exp(1i * w));
              worst2 = max(worst2, max(abs(h3 - h)));
              gd = grpdelay(b, a, 256);
              if any(~isfinite(gd)), error('bad group delay'); end
              n = n + 1;
            end
          end
        end
        "#);
    assert_eq!(num(&i, "n"), 84.0);
    assert!(num(&i, "worst") < 1e-5, "{}", num(&i, "worst"));
    assert!(num(&i, "worst2") < 1e-5, "{}", num(&i, "worst2"));
}

/// Group delay against known cases: a pure delay, a symmetric FIR filter and the closed form of a
/// one-pole filter at zero frequency, a / (1 - a).
#[test]
fn group_delay_of_known_filters() {
    let i = run(
        "d = grpdelay([0 0 0 1], 1, 64); f = grpdelay(fir1(20, 0.3), 1, 64); p = grpdelay(1, [1 -0.8], 512); lo = min(d); hi = max(d); first = f(3); zero = p(1);",
    );
    assert!(close(num(&i, "lo"), 3.0, 1e-12) && close(num(&i, "hi"), 3.0, 1e-12));
    assert!(close(num(&i, "first"), 10.0, 1e-9), "{}", num(&i, "first"));
    assert!(close(num(&i, "zero"), 0.8 / 0.2, 1e-9), "{}", num(&i, "zero"));
}

/// The complex cepstrum of a decaying exponential is a^n / n, and it can be undone.
#[test]
fn complex_cepstrum_has_the_closed_form_and_an_inverse() {
    let i = run(
        "x = 0.5 .^ (0:63); [c, nd] = cceps(x); e = abs(c(2:6) - 0.5 .^ (1:5) ./ (1:5)); worst = max(e); y = icceps(c, nd); back = max(abs(y - x)); s = [0 0 0 x(1:61)]; [cs, ns] = cceps(s); shifted = max(abs(icceps(cs, ns) - s));",
    );
    assert!(num(&i, "worst") < 1e-12, "{}", num(&i, "worst"));
    assert!(num(&i, "back") < 1e-12 && num(&i, "shifted") < 1e-12);
}

/// Repeated roots stay close to their value and complex roots are exact conjugates.
#[test]
fn roots_of_hard_polynomials() {
    let i = run(
        "r = roots(poly([-1 -1 -1 -1])); far = max(abs(r + 1)); w = sort(real(roots(poly(1:12)))); wil = max(abs(w(:)' - (1:12))); q = roots([1 0 0 0 0 -1]); pair = abs(sum(imag(q))); unit = max(abs(abs(q) - 1));",
    );
    assert!(num(&i, "far") < 1e-3, "{}", num(&i, "far"));
    assert!(num(&i, "wil") < 1e-4, "{}", num(&i, "wil"));
    assert_eq!(num(&i, "pair"), 0.0);
    assert!(num(&i, "unit") < 1e-14);
}

#[test]
fn magic_squares_match_matlab() {
    let i = run("a = magic(3); b = magic(4); c = magic(6); d = sum(magic(10)); e = trace(magic(14)); one = magic(1); two = magic(2);");
    assert_eq!(vec(&i, "a"), [8.0, 3.0, 4.0, 1.0, 5.0, 9.0, 6.0, 7.0, 2.0]);
    assert_eq!(vec(&i, "b"), [16.0, 5.0, 9.0, 4.0, 2.0, 11.0, 7.0, 14.0, 3.0, 10.0, 6.0, 15.0, 13.0, 8.0, 12.0, 1.0]);
    // the first column of magic(6) in the documentation
    assert_eq!(vec(&i, "c")[..6], [35.0, 3.0, 31.0, 8.0, 30.0, 4.0]);
    assert!(vec(&i, "d").iter().all(|v| *v == 505.0));
    assert_eq!(num(&i, "e"), 1379.0);
    assert_eq!(num(&i, "one"), 1.0);
    assert_eq!(vec(&i, "two"), [1.0, 4.0, 3.0, 2.0]);
}

#[test]
fn questions_to_the_graphics_get_an_answer() {
    let mut i = run("figure(3); plot(1:3);");
    assert!(i.take_output().is_empty(), "plot must not print its handle");
    i.run("gcf").unwrap();
    assert!(i.take_output().contains('3'));
    i.run("lines(2)").unwrap();
    assert!(i.take_output().contains("0.4470"));
    i.run("f = @(a, b, c) a; n = nargin_of(f);").unwrap();
    assert_eq!(num(&i, "n"), 3.0);
}

#[test]
fn equiripple_filters_take_one_gain_per_edge() {
    let i = run(
        "b = firpm(20, [0 0.3 0.4 1], [1 1 0 0]); n = numel(b); g = sum(b); h = numel(firpm(21, [0 0.3 0.4 1], [0 0 1 1])); e = numel(firpm(21, [0 0.3 0.4 1], [1 1 0 0]));",
    );
    assert_eq!(num(&i, "n"), 21.0);
    assert!((num(&i, "g") - 1.0).abs() < 0.1);
    // a high-pass of odd order is raised by one, as MATLAB does
    assert_eq!(num(&i, "h"), 23.0);
    assert_eq!(num(&i, "e"), 22.0);
}

/// Values of the MATLAB documentation rules: the rate gives seconds, the higher peak wins, widths are
/// taken at half the prominence, and a flat top counts at its first sample.
#[test]
fn findpeaks_with_rate_options_and_all_outputs() {
    let i = run("
x = [0 3 0 1 0 5 0.5 2 0];
[p1, l1, w1, h1] = findpeaks(x);
[p2, l2] = findpeaks(x, 10, 'MinPeakDistance', 0.25);
[p3, l3] = findpeaks(x, 'SortStr', 'descend', 'NPeaks', 2);
[~, l4] = findpeaks(x, 'MinPeakHeight', 1);
[~, l5] = findpeaks([0 2 2 2 0 1 0]);
[~, l6] = findpeaks(x, 'MaxPeakWidth', 0.9);
wrong = 'none';
try, findpeaks(x, 'MinPeakHight', 1); catch e, wrong = e.message; end
");
    assert_eq!(vec(&i, "p1"), [3.0, 1.0, 5.0, 2.0]);
    assert_eq!(vec(&i, "l1"), [2.0, 4.0, 6.0, 8.0]);
    for (w, truth) in vec(&i, "w1").iter().zip([1.0, 1.0, 1.0555555555555556, 0.875]) {
        assert!(close(*w, truth, 1e-12), "{:?}", vec(&i, "w1"));
    }
    assert_eq!(vec(&i, "h1"), [3.0, 1.0, 5.0, 1.5]);
    assert_eq!(vec(&i, "p2"), [3.0, 5.0]);
    assert!(close(vec(&i, "l2")[1], 0.5, 1e-12));
    assert_eq!(vec(&i, "l3"), [6.0, 2.0]);
    // higher than, not equal
    assert_eq!(vec(&i, "l4"), [2.0, 6.0, 8.0]);
    assert_eq!(vec(&i, "l5"), [2.0, 6.0]);
    assert_eq!(vec(&i, "l6"), [8.0]);
    assert!(text_of(&i, "wrong").contains("minpeakhight"), "{}", text_of(&i, "wrong"));
}
