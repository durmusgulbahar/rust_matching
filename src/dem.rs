//! Detector error models: Stim's `.dem` format, as far as matching needs it.
//!
//! [`Dem`] holds `error`, `detector`, `logical_observable`, `shift_detectors` and
//! `repeat` instructions. [`Dem::from_dem_str`] parses Stim's text, and
//! [`Dem::flattened`] expands `repeat` blocks and detector shifts.
//!
//! Targets use Stim's encoding: detectors are their index, observables have the top bit
//! set ([`OBSERVABLE_BIT`]), and the separator `^` between decomposed parts is
//! [`SEPARATOR`] (`u64::MAX`).

pub const OBSERVABLE_BIT: u64 = 1 << 63;
pub const SEPARATOR: u64 = u64::MAX;

pub fn is_detector(t: u64) -> bool {
    t & OBSERVABLE_BIT == 0
}
pub fn is_observable(t: u64) -> bool {
    t != SEPARATOR && t & OBSERVABLE_BIT != 0
}

/// One line of a detector error model.
#[derive(Clone, Debug, PartialEq)]
pub enum DemInstruction {
    /// An independent error mechanism. Targets are sorted inside each part;
    /// parts are separated by [`SEPARATOR`].
    Error {
        probability: f64,
        targets: Vec<u64>,
        tag: String,
    },
    Detector {
        coords: Vec<f64>,
        target: u64,
        tag: String,
    },
    LogicalObservable {
        target: u64,
        tag: String,
    },
    ShiftDetectors {
        coords: Vec<f64>,
        shift: u64,
        tag: String,
    },
    /// `count` repetitions of `body`.
    Repeat {
        count: u64,
        body: Dem,
        tag: String,
    },
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Dem {
    pub instructions: Vec<DemInstruction>,
}

impl Dem {
    /// Whether the model has `repeat` blocks.
    pub fn has_repeats(&self) -> bool {
        self.instructions
            .iter()
            .any(|i| matches!(i, DemInstruction::Repeat { .. }))
    }

    /// The detector shift of the whole model, `repeat` blocks counted in full.
    pub fn total_detector_shift(&self) -> u64 {
        self.instructions
            .iter()
            .map(|i| match i {
                DemInstruction::ShiftDetectors { shift, .. } => *shift,
                DemInstruction::Repeat { count, body, .. } => count * body.total_detector_shift(),
                _ => 0,
            })
            .sum()
    }

    /// The same model without `repeat` blocks or `shift_detectors`: detector ids and
    /// coordinates absolute (Stim's `DetectorErrorModel.flattened`).
    pub fn flattened(&self) -> Dem {
        fn walk(
            dem: &Dem,
            coord_shift: &mut Vec<f64>,
            det_shift: &mut u64,
            out: &mut Vec<DemInstruction>,
        ) {
            for inst in &dem.instructions {
                match inst {
                    DemInstruction::ShiftDetectors { coords, shift, .. } => {
                        if coord_shift.len() < coords.len() {
                            coord_shift.resize(coords.len(), 0.0);
                        }
                        coord_shift
                            .iter_mut()
                            .zip(coords)
                            .for_each(|(a, b)| *a += b);
                        *det_shift += shift;
                    }
                    DemInstruction::Repeat { count, body, .. } => {
                        for _ in 0..*count {
                            walk(body, coord_shift, det_shift, out);
                        }
                    }
                    DemInstruction::Detector {
                        coords,
                        target,
                        tag,
                    } => {
                        if coord_shift.len() < coords.len() {
                            coord_shift.resize(coords.len(), 0.0);
                        }
                        out.push(DemInstruction::Detector {
                            coords: coords
                                .iter()
                                .zip(coord_shift.iter())
                                .map(|(a, b)| a + b)
                                .collect(),
                            target: target + *det_shift,
                            tag: tag.clone(),
                        });
                    }
                    DemInstruction::Error {
                        probability,
                        targets,
                        tag,
                    } => out.push(DemInstruction::Error {
                        probability: *probability,
                        targets: targets
                            .iter()
                            .map(|&t| if is_detector(t) { t + *det_shift } else { t })
                            .collect(),
                        tag: tag.clone(),
                    }),
                    DemInstruction::LogicalObservable { .. } => out.push(inst.clone()),
                }
            }
        }
        let mut out = Vec::new();
        walk(self, &mut Vec::new(), &mut 0, &mut out);
        Dem { instructions: out }
    }
}

impl Dem {
    /// Parses Stim's detector error model text (`.dem`): `error`, `detector`,
    /// `logical_observable`, `shift_detectors` and `repeat` blocks, with tags,
    /// arguments, `D`/`L` targets, `^` separators and `#` comments. Instruction names
    /// are case-insensitive, as in Stim.
    pub fn from_dem_str(text: &str) -> Result<Dem, String> {
        let mut stack: Vec<(Dem, u64, String)> = vec![(Dem::default(), 0, String::new())];
        for (n, raw) in text.lines().enumerate() {
            let line = n + 1;
            let err = |m: String| format!("line {line}: {m}");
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
                let (body, count, tag) = stack.pop().unwrap();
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
            let target = |t: &str| -> Result<u64, String> {
                if t == "^" {
                    Ok(SEPARATOR)
                } else if let Some(d) = t.strip_prefix('D') {
                    number(d)
                } else if let Some(l) = t.strip_prefix('L') {
                    Ok(number(l)? | OBSERVABLE_BIT)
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
                    stack.push((Dem::default(), number(count)?, tag));
                    continue;
                }
                other => return Err(err(format!("unknown instruction '{other}'"))),
            };
            stack.last_mut().unwrap().0.instructions.push(inst);
        }
        if stack.len() != 1 {
            return Err("a repeat block was not closed".to_string());
        }
        Ok(stack.pop().unwrap().0)
    }
}

impl std::str::FromStr for Dem {
    type Err = String;
    fn from_str(text: &str) -> Result<Dem, String> {
        Dem::from_dem_str(text)
    }
}
