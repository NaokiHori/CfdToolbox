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
    doc.operator("streamfunction_function", 3, {
        let phys_streamfunction_symbol = common.phys_streamfunction_symbol.clone();
        move |args| Expr::function(&phys_streamfunction_symbol, args)
    });
    doc.symbol("pressure", "p");
    let original_temperature = doc.symbol("original_temperature", r"T^{\prime}");
    doc.operator("original_temperature_function", 3, {
        let original_temperature = original_temperature.clone();
        move |args| Expr::function(&original_temperature, args)
    });
    doc.operator("phys_temperature_function", 3, {
        let phys_temperature_symbol = common.phys_temperature_symbol.clone();
        move |args| Expr::function(&phys_temperature_symbol, args)
    });
    doc.operator("fourier", 1, {
        let fourier_symbol = common.fourier_symbol.clone();
        move |args| Expr::subscript(&fourier_symbol, &args[0])
    });
    doc.operator("fourier_function", 1, {
        let x = common.x.clone();
        let fourier_symbol = common.fourier_symbol.clone();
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
