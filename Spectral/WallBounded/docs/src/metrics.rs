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
    doc.operator("evaluated_between", 3, |args| {
        Expr::evaluated_between(&args[0], &args[1], &args[2])
    });
    doc.symbol("heat_flux", r"J");
    doc.symbol("nusselt_number", r"\mathrm{Nu}");
    let dissipation_symbol = doc.symbol("dissipation_symbol", r"\epsilon");
    doc.def(
        "thermal_dissipation",
        Expr::subscript(&dissipation_symbol, &common.phys_temperature_symbol),
    );
    doc.def(
        "kinetic_dissipation",
        Expr::subscript(&dissipation_symbol, &common.phys_streamfunction_symbol),
    );
    let markdown = doc.render()?;
    std::fs::write(output, markdown)?;
    Ok(())
}
