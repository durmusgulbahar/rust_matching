//! Detector error models: Stim's `.dem` format, as far as matching needs it.
//!
//! [`Dem`] holds `error`, `detector`, `logical_observable`, `shift_detectors` and
//! `repeat` instructions. [`Dem::from_dem_str`] parses Stim's text. Matching walks
//! `repeat` blocks and detector shifts as written, without expanding them in memory.
//!
//! Targets use Stim's encoding: detectors are their index, observables have the top bit
//! set ([`OBSERVABLE_BIT`]), and the separator `^` between decomposed parts is
//! [`SEPARATOR`] (`u64::MAX`).

use crate::Error;

/// Set in an observable target: `L k` is `k | OBSERVABLE_BIT`.
pub const OBSERVABLE_BIT: u64 = 1 << 63;
/// The `^` between the decomposed parts of an error.
pub const SEPARATOR: u64 = u64::MAX;

/// Whether target `t` is a detector (`D k` is `k`).
pub fn is_detector(t: u64) -> bool {
    t & OBSERVABLE_BIT == 0
}
/// Whether target `t` is an observable.
pub fn is_observable(t: u64) -> bool {
    t != SEPARATOR && t & OBSERVABLE_BIT != 0
}

/// One line of a detector error model.
#[derive(Clone, Debug, PartialEq)]
pub enum DemInstruction {
    /// An independent error mechanism. Targets are sorted inside each part;
    /// parts are separated by [`SEPARATOR`].
    Error {
        /// The probability that the error happens.
        probability: f64,
        /// Detectors and observables it flips, with separators.
        targets: Vec<u64>,
        /// The tag in square brackets, or empty.
        tag: String,
    },
    /// Declares a detector, with optional coordinates.
    Detector {
        /// Coordinates, before shifts.
        coords: Vec<f64>,
        /// The detector, before shifts.
        target: u64,
        /// The tag in square brackets, or empty.
        tag: String,
    },
    /// Declares a logical observable.
    LogicalObservable {
        /// The observable, with [`OBSERVABLE_BIT`] set.
        target: u64,
        /// The tag in square brackets, or empty.
        tag: String,
    },
    /// Adds `shift` to the detectors (and `coords` to the coordinates) of what follows.
    ShiftDetectors {
        /// Added to the coordinates of later detectors.
        coords: Vec<f64>,
        /// Added to the ids of later detectors.
        shift: u64,
        /// The tag in square brackets, or empty.
        tag: String,
    },
    /// `count` repetitions of `body`.
    Repeat {
        /// How many times the body runs.
        count: u64,
        /// The repeated instructions.
        body: Dem,
        /// The tag in square brackets, or empty.
        tag: String,
    },
}

/// A detector error model: Stim's `.dem` instructions, `repeat` blocks kept folded.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Dem {
    /// The instructions in order.
    pub instructions: Vec<DemInstruction>,
}

impl Dem {
    /// Parses Stim's detector error model text (`.dem`): `error`, `detector`,
    /// `logical_observable`, `shift_detectors` and `repeat` blocks, with tags,
    /// arguments, `D`/`L` targets, `^` separators and `#` comments. Instruction names
    /// are case-insensitive, as in Stim.
    pub fn from_dem_str(text: &str) -> Result<Dem, Error> {
        // Open blocks: body, count, tag and the line that opened it.
        let mut stack: Vec<(Dem, u64, String, usize)> = vec![(Dem::default(), 0, String::new(), 0)];
        for (n, raw) in text.lines().enumerate() {
            let line = n + 1;
            let err = |message: String| Error::Parse { line, message };
            let rest = raw.trim_start();
            if rest.is_empty() || rest.starts_with('#') {
                continue;
            }
            if let Some(after) = rest.strip_prefix('}') {
                if !after.trim().is_empty() && !after.trim_start().starts_with('#') {
                    return Err(err("unexpected text after '}'".into()));
                }
                if stack.len() == 1 {
                    return Err(err("'}' without an open repeat block".into()));
                }
                let (body, count, tag, _) = stack.pop().unwrap();
                stack
                    .last_mut()
                    .unwrap()
                    .0
                    .instructions
                    .push(DemInstruction::Repeat { count, body, tag });
                continue;
            }
            let name_len = rest
                .find(|c: char| !(c.is_ascii_alphanumeric() || c == '_'))
                .unwrap_or(rest.len());
            let name = rest[..name_len].to_ascii_lowercase();
            let mut rest = &rest[name_len..];
            let mut tag = String::new();
            if let Some(t) = rest.strip_prefix('[') {
                let mut chars = t.char_indices();
                let mut end = None;
                while let Some((i, c)) = chars.next() {
                    match c {
                        ']' => {
                            end = Some(i);
                            break;
                        }
                        '\\' => match chars.next() {
                            Some((_, 'n')) => tag.push('\n'),
                            Some((_, 'r')) => tag.push('\r'),
                            Some((_, 'B')) => tag.push('\\'),
                            Some((_, 'C')) => tag.push(']'),
                            _ => return Err(err("bad escape sequence in a tag".into())),
                        },
                        c => tag.push(c),
                    }
                }
                let Some(end) = end else {
                    return Err(err("a tag wasn't closed with ']'".into()));
                };
                rest = &t[end + 1..];
            }
            let rest = rest.split('#').next().unwrap();
            let mut args = Vec::new();
            let rest = if let Some(r) = rest.strip_prefix('(') {
                let Some(close) = r.find(')') else {
                    return Err(err("missing ')'".into()));
                };
                for a in r[..close].split(',') {
                    let a = a.trim();
                    args.push(
                        a.parse::<f64>()
                            .map_err(|_| err(format!("bad argument '{a}'")))?,
                    );
                }
                &r[close + 1..]
            } else {
                rest
            };
            let tokens: Vec<&str> = rest.split_whitespace().collect();
            // Ids at or above 2^63 would collide with the observable bit and the separator.
            let number = |t: &str| {
                t.parse::<u64>()
                    .ok()
                    .filter(|&x| x < OBSERVABLE_BIT)
                    .ok_or_else(|| err(format!("bad number '{t}'")))
            };
            let target = |t: &str| -> Result<u64, Error> {
                if t == "^" {
                    Ok(SEPARATOR)
                } else if let Some(d) = t.strip_prefix('D') {
                    number(d)
                } else if let Some(l) = t.strip_prefix('L') {
                    // L(2^63 - 1) would be the separator.
                    let k = number(l)?;
                    if k == OBSERVABLE_BIT - 1 {
                        return Err(err(format!("bad number '{l}'")));
                    }
                    Ok(k | OBSERVABLE_BIT)
                } else {
                    Err(err(format!("bad target '{t}'")))
                }
            };
            let inst = match name.as_str() {
                "error" => {
                    if args.len() != 1 {
                        return Err(err("error takes one probability".into()));
                    }
                    if !(0.0..=1.0).contains(&args[0]) {
                        return Err(err(format!(
                            "error probability {} is not between 0 and 1",
                            args[0]
                        )));
                    }
                    let targets = tokens
                        .iter()
                        .map(|t| target(t))
                        .collect::<Result<Vec<_>, _>>()?;
                    DemInstruction::Error {
                        probability: args[0],
                        targets,
                        tag,
                    }
                }
                "detector" => {
                    let [t] = tokens[..] else {
                        return Err(err("detector takes one target".into()));
                    };
                    let target = target(t)?;
                    if !is_detector(target) {
                        return Err(err("detector takes a D target".into()));
                    }
                    DemInstruction::Detector {
                        coords: args,
                        target,
                        tag,
                    }
                }
                "logical_observable" => {
                    let [t] = tokens[..] else {
                        return Err(err("logical_observable takes one target".into()));
                    };
                    let target = target(t)?;
                    if !is_observable(target) {
                        return Err(err("logical_observable takes an L target".into()));
                    }
                    DemInstruction::LogicalObservable { target, tag }
                }
                "shift_detectors" => {
                    let [t] = tokens[..] else {
                        return Err(err("shift_detectors takes one number".into()));
                    };
                    DemInstruction::ShiftDetectors {
                        coords: args,
                        shift: number(t)?,
                        tag,
                    }
                }
                "repeat" => {
                    let [count, "{"] = tokens[..] else {
                        return Err(err("expected 'repeat N {'".into()));
                    };
                    if stack.len() > crate::MAX_BLOCK_DEPTH {
                        return Err(err(crate::too_deep()));
                    }
                    stack.push((Dem::default(), number(count)?, tag, line));
                    continue;
                }
                other => return Err(err(format!("unknown instruction '{other}'"))),
            };
            stack.last_mut().unwrap().0.instructions.push(inst);
        }
        if let [_, .., (_, _, _, line)] = stack[..] {
            return Err(Error::Parse {
                line,
                message: "this repeat block was not closed".to_string(),
            });
        }
        Ok(stack.pop().unwrap().0)
    }
}

impl std::str::FromStr for Dem {
    type Err = Error;
    fn from_str(text: &str) -> Result<Dem, Error> {
        Dem::from_dem_str(text)
    }
}
