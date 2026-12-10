use komainu::{Document, Expr, Vocabulary};

pub fn exec(
    vocabulary: &Vocabulary,
    common: &crate::Common,
    input: &str,
    output: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    let template = std::fs::read_to_string(input)?;
    let mut doc = Document::new(template);
    doc.import(vocabulary);
    doc.operator("streamfunction_function", 3, {
        let phys_streamfunction_symbol = common.phys_streamfunction_symbol.clone();
        move |args| Expr::function(&phys_streamfunction_symbol, args)
    });
    doc.symbol("pressure", "p");
    let kronecker_delta_symbol = doc.symbol("kronecker_delta_symbol", r"\delta");
    doc.operator("kronecker_delta", 2, {
        let kronecker_delta_symbol = kronecker_delta_symbol.clone();
        move |args| Expr::subscript(&kronecker_delta_symbol, Expr::list([&args[0], &args[1]]))
    });
    let exponential_symbol = doc.symbol("exponential_symbol", r"\exp");
    doc.operator("exponential_function", 1, {
        let exponential_symbol = exponential_symbol.clone();
        move |args| Expr::function(&exponential_symbol, args)
    });
    let original_temperature = doc.symbol("original_temperature", r"T^{\prime}");
    doc.operator("original_temperature_function", 3, {
        let original_temperature = original_temperature.clone();
        move |args| Expr::function(&original_temperature, args)
    });
    doc.operator("phys_temperature_function", 3, {
        let phys_temperature_symbol = common.phys_temperature_symbol.clone();
        move |args| Expr::function(&phys_temperature_symbol, args)
    });
    let fourier_symbol = doc.symbol("fourier_symbol", "F");
    doc.operator("fourier", 1, {
        let fourier_symbol = fourier_symbol.clone();
        move |args| Expr::subscript(&fourier_symbol, &args[0])
    });
    doc.operator("fourier_function", 1, {
        let x = common.x.clone();
        let fourier_symbol = fourier_symbol.clone();
        move |args| Expr::function(Expr::subscript(&fourier_symbol, &args[0]), [&x])
    });
    let ux = doc.symbol("ux", "u_x");
    doc.operator("ux_function", 3, {
        let ux = ux.clone();
        move |args| Expr::function(&ux, args)
    });
    let uy = doc.symbol("uy", "u_y");
    doc.operator("uy_function", 3, {
        let uy = uy.clone();
        move |args| Expr::function(&uy, args)
    });
    let markdown = doc.render()?;
    std::fs::write(output, markdown)?;
    Ok(())
}
