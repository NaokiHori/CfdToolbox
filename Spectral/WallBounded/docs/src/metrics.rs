use komainu::{Document, Vocabulary};

pub fn exec(
    vocabulary: &Vocabulary,
    input: &str,
    output: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    let template = std::fs::read_to_string(input)?;
    let mut doc = Document::new(template);
    doc.import(vocabulary);
    doc.symbol("heat_flux_on_the_walls_symbol", r"J");
    doc.symbol("heat_flux_on_the_walls_conductive", r"J_0");
    let markdown = doc.render()?;
    std::fs::write(output, markdown)?;
    Ok(())
}
