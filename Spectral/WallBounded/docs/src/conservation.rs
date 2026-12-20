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
    let quadratic_quantity_symbol = doc.symbol("quadratic_quantity_symbol", "q");
    doc.def(
        "temperature_quadratic_quantity",
        Expr::subscript(&quadratic_quantity_symbol, &common.phys_temperature_symbol),
    );
    doc.def(
        "streamfunction_quadratic_quantity",
        Expr::subscript(
            &quadratic_quantity_symbol,
            &common.phys_streamfunction_symbol,
        ),
    );
    let volume_integrated_quadratic_quantity_symbol =
        doc.symbol("volume_integrated_quadratic_quantity_symbol", "E");
    doc.def(
        "volume_integrated_temperature_quadratic_quantity",
        Expr::subscript(
            &volume_integrated_quadratic_quantity_symbol,
            &common.phys_temperature_symbol,
        ),
    );
    doc.def(
        "volume_integrated_streamfunction_quadratic_quantity",
        Expr::subscript(
            &volume_integrated_quadratic_quantity_symbol,
            &common.phys_streamfunction_symbol,
        ),
    );
    doc.symbol("y_dof_spectral", "N");
    doc.symbol("y_dof_physical", "M");
    let arbitrary_coefficient_symbol = doc.symbol("arbitrary_coefficient_symbol", "C");
    doc.operator("arbitrary_coefficient", 2, {
        move |args| {
            Expr::function(
                Expr::subscript(&arbitrary_coefficient_symbol, &args[0]),
                [&args[1]],
            )
        }
    });
    let markdown = doc.render()?;
    std::fs::write(output, markdown)?;
    Ok(())
}
