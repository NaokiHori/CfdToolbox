use komainu::{Document, Expr, Vocabulary};

pub fn exec(
    common: &crate::Common,
    vocabulary: &Vocabulary,
    input: &str,
    output: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    let template = std::fs::read_to_string(input)?;
    let mut doc = Document::new(template);
    doc.import(vocabulary);
    let physical_symbol = doc.symbol("physical_symbol", "g");
    doc.symbol("physical_another_symbol", "h");
    let spectral_symbol = doc.symbol("spectral_symbol", r"\gamma");
    let spectral_another_symbol = doc.symbol("spectral_another_symbol", r"\eta");
    doc.operator("physical_function", 1, {
        let physical_symbol = physical_symbol.clone();
        move |args| Expr::function(&physical_symbol, args)
    });
    doc.operator("spectral", 1, {
        let spectral_symbol = spectral_symbol.clone();
        move |args| Expr::subscript(&spectral_symbol, &args[0])
    });
    doc.operator("spectral_another", 1, {
        let spectral_another_symbol = spectral_another_symbol.clone();
        move |args| Expr::subscript(&spectral_another_symbol, &args[0])
    });
    doc.operator("fourier", 1, {
        let fourier_symbol = common.fourier_symbol.clone();
        move |args| Expr::subscript(&fourier_symbol, &args[0])
    });
    let markdown = doc.render()?;
    std::fs::write(output, markdown)?;
    Ok(())
}
