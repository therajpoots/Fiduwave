//! Every function of the library has an example, and every example runs and shows something.

use fiduwave_mlang::{Interp, builtins};

#[test]
fn every_function_has_an_example_that_runs() {
    let folder = std::env::temp_dir().join(format!("fiduwave-examples-{}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let mut problems = Vec::new();
    for b in builtins::all() {
        let Some(code) = builtins::example(b.name) else {
            problems.push(format!("{}: no example", b.name));
            continue;
        };
        if !code.contains(b.name) {
            problems.push(format!("{}: the example does not use it", b.name));
        }
        let mut interp = Interp::new();
        interp.script_dir = Some(folder.clone());
        interp.set_time_limit(30.0);
        let result = interp.run(code);
        let printed = interp.take_output();
        if let Err(e) = result {
            problems.push(format!("{}: {} ({code})", b.name, e.message));
        } else if printed.trim().is_empty() && interp.plots.figures.iter().all(|f| f.axes.is_empty()) {
            problems.push(format!("{}: shows nothing ({code})", b.name));
        } else if printed.contains("NaN") && !code.contains("NaN") && b.name != "str2double" {
            problems.push(format!("{}: gives NaN ({code}): {}", b.name, printed.trim()));
        }
    }
    let _ = std::fs::remove_dir_all(&folder);
    assert!(problems.is_empty(), "{} problems:\n{}", problems.len(), problems.join("\n"));
}

#[test]
fn no_example_is_left_without_a_function() {
    let text = include_str!("../examples.txt");
    for line in text.lines().filter(|l| !l.is_empty() && !l.starts_with('#')) {
        let name = line.split(':').next().unwrap();
        assert!(builtins::lookup(name).is_some(), "no function is named {name}");
    }
}

#[test]
fn help_shows_groups_and_examples() {
    let mut interp = Interp::new();
    interp.run("help").unwrap();
    let groups = interp.take_output();
    assert!(groups.contains("graphics") && groups.contains("windows"), "{groups}");
    interp.run("help windows").unwrap();
    assert!(interp.take_output().contains("Hann window."));
    interp.run("help fft").unwrap();
    assert!(interp.take_output().contains("Example:"));
    interp.run("help text functions").unwrap();
    assert!(interp.take_output().contains("strtrim"));
    interp.run("help nothing_like_this").unwrap();
    assert!(interp.take_output().contains("No help found"));
}

/// Marks, their names and the limits of a 3-D axis reach the figure, and a new plot starts fresh.
#[test]
fn axes_take_marks_and_forget_them() {
    let mut interp = Interp::new();
    interp.run("bar([3 1 2]); xticks([1 3]); xticklabels({'a', 'c'}); title('old'); set(gca, 'YTick', [0 2]);").unwrap();
    let axes = interp.plots.axes().clone();
    assert_eq!(axes.xticks.at, Some(vec![1.0, 3.0]));
    assert_eq!(axes.xticks.names, Some(vec!["a".into(), "c".into()]));
    assert_eq!(axes.yticks.at, Some(vec![0.0, 2.0]));
    interp.run("v = xticks;").unwrap();
    assert_eq!(interp.get_var("v").unwrap().to_vec().unwrap(), [1.0, 3.0]);
    interp.run("plot(1:3)").unwrap();
    let axes = interp.plots.axes().clone();
    assert_eq!(axes.xticks.at, None);
    assert!(axes.title.is_empty());
    interp.run("surf(peaks(9)); zlim([-2 2]); hold on; plot(1:3)").unwrap();
    assert_eq!(interp.plots.axes().zlim, Some((-2.0, 2.0)));
}
