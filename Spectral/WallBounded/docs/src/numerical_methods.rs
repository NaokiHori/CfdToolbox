use komainu::{Document, Expr, Vocabulary};

pub fn exec(
    common: &crate::Common,
    vocabulary: &Vocabulary,
    vocabulary_2d: &Vocabulary,
    input: &str,
    output: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    let template = std::fs::read_to_string(input)?;
    let mut doc = Document::new(template);
    doc.import(vocabulary);
    doc.import(vocabulary_2d);
    let current_step = doc.symbol("current_step", "k");
    doc.def("previous_step", &current_step - Expr::integer(1));
    doc.def("next_step", &current_step + Expr::integer(1));
    doc.symbol("implicit_parameter", r"\zeta");
    doc.symbol("time_step_size", r"\Delta t");
    doc.symbol("runge_kutta_explicit_current", r"\alpha");
    doc.symbol("runge_kutta_explicit_previous", r"\beta");
    doc.symbol("runge_kutta_implicit", r"\gamma");
    let explicit_terms_symbol = doc.symbol("explicit_terms_symbol", "E");
    doc.operator("temperature_explicit_terms", 2, {
        let explicit_terms_symbol = explicit_terms_symbol.clone();
        let spec_temperature_symbol = common.spec_temperature_symbol.clone();
        move |args| {
            Expr::subscript(
                Expr::paren(Expr::subscript(
                    &explicit_terms_symbol,
                    &spec_temperature_symbol,
                )),
                Expr::list([&args[0], &args[1]]),
            )
        }
    });
    doc.operator("streamfunction_explicit_terms", 2, {
        let explicit_terms_symbol = explicit_terms_symbol.clone();
        let spec_streamfunction_symbol = common.spec_streamfunction_symbol.clone();
        move |args| {
            Expr::subscript(
                Expr::paren(Expr::subscript(
                    &explicit_terms_symbol,
                    &spec_streamfunction_symbol,
                )),
                Expr::list([&args[0], &args[1]]),
            )
        }
    });
    let implicit_terms_symbol = doc.symbol("implicit_terms_symbol", "I");
    doc.operator("temperature_implicit_terms", 2, {
        let implicit_terms_symbol = implicit_terms_symbol.clone();
        let spec_temperature_symbol = common.spec_temperature_symbol.clone();
        move |args| {
            Expr::subscript(
                Expr::paren(Expr::subscript(
                    &implicit_terms_symbol,
                    &spec_temperature_symbol,
                )),
                Expr::list([&args[0], &args[1]]),
            )
        }
    });
    doc.operator("streamfunction_implicit_terms", 2, {
        let implicit_terms_symbol = implicit_terms_symbol.clone();
        let spec_streamfunction_symbol = common.spec_streamfunction_symbol.clone();
        move |args| {
            Expr::subscript(
                Expr::paren(Expr::subscript(
                    &implicit_terms_symbol,
                    &spec_streamfunction_symbol,
                )),
                Expr::list([&args[0], &args[1]]),
            )
        }
    });
    doc.operator("step_at", 2, |args| Expr::superscript(&args[0], &args[1]));
    let markdown = doc.render()?;
    std::fs::write(output, markdown)?;
    Ok(())
}
