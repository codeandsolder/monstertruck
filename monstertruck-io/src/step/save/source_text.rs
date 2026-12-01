//! Canonical reserialization of the parsed Part 21 record graph.
//! This is not a byte-preserving view of the original text.

use std::fmt::Write as _;
use step_p21::ast::{EntityInstance, Name, Parameter, Record};

/// Append a canonical Part 21 entity instance.
pub fn write_entity(entity: &EntityInstance, out: &mut String) {
    match entity {
        EntityInstance::Simple { id, record } => {
            let _ = write!(out, "#{id}=");
            write_record(record, out);
            out.push(';');
        }
        EntityInstance::Complex { id, subsuper } => {
            let _ = write!(out, "#{id}=(");
            for record in &subsuper.0 {
                write_record(record, out);
            }
            out.push_str(");");
        }
    }
}

/// Append a canonical Part 21 simple record.
pub fn write_record(record: &Record, out: &mut String) {
    out.push_str(&record.name);
    write_param(&record.parameter, out);
}

/// Append a canonical Part 21 parameter without losing integer identity.
pub fn write_param(param: &Parameter, out: &mut String) {
    match param {
        Parameter::Typed { keyword, parameter } => {
            out.push_str(keyword);
            out.push('(');
            write_param(parameter, out);
            out.push(')');
        }
        Parameter::Integer(v) => {
            let _ = write!(out, "{v}");
        }
        Parameter::Real(v) => write_real(*v, out),
        Parameter::String(s) => write_step_string(s, out),
        Parameter::Enumeration(s) => {
            out.push('.');
            out.push_str(s);
            out.push('.');
        }
        Parameter::List(items) => {
            out.push('(');
            for (i, item) in items.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                write_param(item, out);
            }
            out.push(')');
        }
        Parameter::Ref(Name::Entity(id)) => {
            let _ = write!(out, "#{id}");
        }
        Parameter::Ref(Name::Value(id)) => {
            let _ = write!(out, "@{id}");
        }
        Parameter::Ref(Name::ConstantEntity(s)) => {
            out.push('#');
            out.push_str(s);
        }
        Parameter::Ref(Name::ConstantValue(s)) => {
            out.push('@');
            out.push_str(s);
        }
        Parameter::NotProvided => out.push('$'),
        Parameter::Omitted => out.push('*'),
    }
}

/// Reserialize a parsed string body. The parser unescapes doubled
/// apostrophes but retains Part 21 control directives and reverse solidi.
/// Preserve directive syntax and normalize raw Unicode to Part 21 escapes.
fn write_step_string(s: &str, out: &mut String) {
    out.push('\'');
    let mut width = 0;
    for ch in s.chars() {
        let next_width = if ch.is_ascii_graphic() || ch == ' ' {
            0
        } else if u32::from(ch) <= 0xFFFF {
            4
        } else {
            8
        };
        if width != next_width {
            if width != 0 {
                out.push_str("\\X0\\");
            }
            if next_width == 4 {
                out.push_str("\\X2\\");
            } else if next_width == 8 {
                out.push_str("\\X4\\");
            }
            width = next_width;
        }
        if width == 0 {
            out.push(ch);
            if ch == '\'' {
                out.push('\'');
            }
        } else {
            let _ = write!(out, "{:0width$X}", u32::from(ch));
        }
    }
    if width != 0 {
        out.push_str("\\X0\\");
    }
    out.push('\'');
}

fn write_real(v: f64, out: &mut String) {
    let start = out.len();
    let _ = write!(out, "{v}");
    if !out[start..].contains(['.', 'e', 'E']) {
        out.push('.');
    }
}

/// Format a parsed REAL parameter for a Part 21 record.
#[must_use = "The formatted STEP value is returned rather than written to a buffer."]
pub fn format_real(v: f64) -> String {
    let mut out = String::new();
    write_real(v, &mut out);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn canonical_source_record_roundtrips_nested_parameters_and_large_ids() -> anyhow::Result<()> {
        let authored: EntityInstance = "#9007199254740993=(A(9007199254740993,1.25,#12,@4,$,*,.T.)B(LENGTH_MEASURE(1.0),('a',(2.,3.))));".parse()?;
        let mut text = String::new();
        write_entity(&authored, &mut text);
        assert!(text.contains("#9007199254740993"));
        assert_eq!(text.parse::<EntityInstance>()?, authored);
        for source in [
            r"#5=LABEL('\X2\0141\X0\ \X4\0001F600\X0\ \\');",
            "#5=LABEL('');",
            "#5=LABEL('''');",
        ] {
            let text_record: EntityInstance = source.parse()?;
            let mut text = String::new();
            write_entity(&text_record, &mut text);
            assert_eq!(text, source);
            assert_eq!(text.parse::<EntityInstance>()?, text_record);
        }
        Ok(())
    }

    #[test]
    fn canonical_strings_normalize_unicode_without_reencoding_directives() -> anyhow::Result<()> {
        let authored: EntityInstance =
            r"#5=LABEL('quote '' slash \\ Ł任何😀\X2\0041\X0\');".parse()?;
        let expected =
            r"#5=LABEL('quote '' slash \\ \X2\01414EFB4F55\X0\\X4\0001F600\X0\\X2\0041\X0\');";
        let mut text = String::new();
        write_entity(&authored, &mut text);
        assert_eq!(text, expected);
        let canonical: EntityInstance = text.parse()?;
        let mut again = String::new();
        write_entity(&canonical, &mut again);
        assert_eq!(again, expected);
        Ok(())
    }
}
