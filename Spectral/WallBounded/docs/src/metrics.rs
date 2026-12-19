use komainu::{Document, Expr, Vocabulary};

pub fn exec(
    vocabulary: &Vocabulary,
    input: &str,
    output: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    let template = std::fs::read_to_string(input)?;
    let mut doc = Document::new(template);
    doc.import(vocabulary);
    doc.operator("evaluated_between", 3, |args| {
        Expr::evaluated_between(&args[0], &args[1], &args[2])
    });
    doc.symbol("heat_flux", r"J");
    doc.symbol("thermal_dissipation", r"\epsilon_T");
    let markdown = doc.render()?;
    std::fs::write(output, markdown)?;
    Ok(())
}
