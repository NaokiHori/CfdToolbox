use komainu::{Document, Expr, Vocabulary};

pub fn exec(
    vocabulary: &Vocabulary,
    input: &str,
    output: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    let template = std::fs::read_to_string(input)?;
    let mut doc = Document::new(template);
    doc.import(vocabulary);
    doc.symbol("length", "L");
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
    let fourier_symbol = doc.symbol("fourier_symbol", "F");
    doc.operator("fourier", 1, {
        move |args| Expr::subscript(&fourier_symbol, &args[0])
    });
    let exponential_symbol = doc.symbol("exponential_symbol", r"\exp");
    doc.operator("exponential", 1, {
        move |args| Expr::function(&exponential_symbol, args)
    });
    let kronecker_delta_symbol = doc.symbol("kronecker_delta_symbol", r"\delta");
    doc.operator("kronecker_delta", 2, {
        let kronecker_delta_symbol = kronecker_delta_symbol.clone();
        move |args| Expr::subscript(&kronecker_delta_symbol, Expr::list([&args[0], &args[1]]))
    });
    let markdown = doc.render()?;
    std::fs::write(output, markdown)?;
    Ok(())
}
