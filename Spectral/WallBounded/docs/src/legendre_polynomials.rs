use komainu::{Document, Expr};

fn add_wavenumber(base: &Expr, wavenumber: &Expr) -> Expr {
    Expr::subscript(base, wavenumber)
}

fn differentiate(f: &Expr, order: &Expr) -> Expr {
    Expr::superscript(f, Expr::paren(order))
}

fn add_indices(symbol: &Expr, indices: [&Expr; 2]) -> Expr {
    Expr::subscript(symbol, Expr::list(indices))
}

pub fn exec(
    common: &crate::Common,
    input: &str,
    output: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    let template = std::fs::read_to_string(input)?;
    let mut doc = Document::new(template);
    let x = doc.symbol("x", "x");
    doc.symbol("i", "i");
    doc.symbol("k", "k");
    doc.symbol("l", "l");
    doc.symbol("m", "m");
    doc.symbol("n", "n");
    doc.symbol("dof", "N");
    let kronecker_delta_symbol = doc.symbol("kronecker_delta_symbol", r"\delta");
    doc.operator("kronecker_delta", 2, {
        let kronecker_delta_symbol = kronecker_delta_symbol.clone();
        move |args| Expr::subscript(&kronecker_delta_symbol, Expr::list([&args[0], &args[1]]))
    });
    let conjugate_symbol = doc.symbol("conjugate_symbol", "*");
    doc.operator("conjugate", 1, {
        move |args| Expr::superscript(&args[0], &conjugate_symbol)
    });
    let gauss_legendre_quadrature_node_symbol =
        doc.symbol("gauss_legendre_quadrature_node_symbol", "x");
    let gauss_legendre_quadrature_weight_symbol =
        doc.symbol("gauss_legendre_quadrature_weight_symbol", "w");
    let legendre_symbol = doc.symbol("legendre_symbol", "P");
    let temperature_basis_symbol = doc.symbol("temperature_basis_symbol", "Q");
    let phys_temperature_symbol = doc.symbol("phys_temperature_symbol", "T");
    let phys_streamfunction_symbol = doc.symbol("phys_streamfunction_symbol", r"\psi");
    let spec_modulated_streamfunction_symbol =
        doc.symbol("spec_modulated_streamfunction_symbol", r"\varphi");
    doc.operator("streamfunction_function", 1, {
        let phys_streamfunction_symbol = phys_streamfunction_symbol.clone();
        move |args| Expr::function(&phys_streamfunction_symbol, args)
    });
    doc.operator("phys_streamfunction", 1, {
        let phys_streamfunction_symbol = phys_streamfunction_symbol.clone();
        move |args| Expr::subscript(&phys_streamfunction_symbol, &args[0])
    });
    doc.operator("spec_streamfunction", 1, {
        let spec_streamfunction_symbol = common.spec_streamfunction_symbol.clone();
        move |args| add_wavenumber(&spec_streamfunction_symbol, &args[0])
    });
    doc.operator("spec_modulated_streamfunction", 1, {
        move |args| add_wavenumber(&spec_modulated_streamfunction_symbol, &args[0])
    });
    doc.operator("fraction", 2, move |args| {
        Expr::fraction(&args[0], &args[1])
    });
    doc.operator("sum_over", 2, move |args| {
        Expr::sum_over(&args[0], &args[1])
    });
    doc.operator("sum_between", 4, move |args| {
        Expr::sum_between(&args[0], &args[1], &args[2], &args[3])
    });
    doc.operator("differentiate", 2, move |args| {
        differentiate(&args[0], &args[1])
    });
    doc.operator("inner_product", 2, move |args| {
        Expr::angle(Expr::list([&args[0], &args[1]]))
    });
    doc.operator("evaluated_between", 3, move |args| {
        Expr::evaluated_between(&args[0], &args[1], &args[2])
    });
    doc.operator("gauss_legendre_quadrature_node", 1, {
        let gauss_legendre_quadrature_node_symbol = gauss_legendre_quadrature_node_symbol.clone();
        move |args| Expr::subscript(&gauss_legendre_quadrature_node_symbol, &args[0])
    });
    doc.operator("gauss_legendre_quadrature_weight", 1, {
        let gauss_legendre_quadrature_weight_symbol =
            gauss_legendre_quadrature_weight_symbol.clone();
        move |args| Expr::subscript(&gauss_legendre_quadrature_weight_symbol, &args[0])
    });
    doc.operator("legendre_function", 2, {
        let legendre_symbol = legendre_symbol.clone();
        move |args| Expr::function(add_wavenumber(&legendre_symbol, &args[0]), &args[1..])
    });
    doc.operator("legendre_function_differentiated", 3, {
        let legendre_symbol = legendre_symbol.clone();
        move |args| {
            Expr::function(
                differentiate(&add_wavenumber(&legendre_symbol, &args[0]), &args[1]),
                &args[2..],
            )
        }
    });
    doc.operator("temperature_basis_function", 2, {
        let temperature_basis_symbol = temperature_basis_symbol.clone();
        move |args| {
            Expr::function(
                add_wavenumber(&temperature_basis_symbol, &args[0]),
                &args[1..],
            )
        }
    });
    let streamfunction_basis_symbol = doc.symbol("streamfunction_basis_symbol", "R");
    doc.operator("streamfunction_basis_function", 2, {
        let streamfunction_basis_symbol = streamfunction_basis_symbol.clone();
        move |args| {
            Expr::function(
                add_wavenumber(&streamfunction_basis_symbol, &args[0]),
                &args[1..],
            )
        }
    });
    doc.operator("phys_temperature", 1, {
        let phys_temperature_symbol = phys_temperature_symbol.clone();
        move |args| Expr::subscript(&phys_temperature_symbol, &args[0])
    });
    doc.operator("spec_temperature", 1, {
        let spec_temperature_symbol = common.spec_temperature_symbol.clone();
        move |args| add_wavenumber(&spec_temperature_symbol, &args[0])
    });
    doc.operator("temperature_function", 1, {
        let phys_temperature_symbol = phys_temperature_symbol.clone();
        move |args| Expr::function(&phys_temperature_symbol, args)
    });
    doc.operator("legendre_operator", 2, {
        let legendre_symbol = legendre_symbol.clone();
        move |args| add_indices(&legendre_symbol, [&args[0], &args[1]])
    });
    doc.operator("temperature_basis_operator", 2, {
        let temperature_basis_symbol = temperature_basis_symbol.clone();
        move |args| add_indices(&temperature_basis_symbol, [&args[0], &args[1]])
    });
    doc.operator("streamfunction_basis_operator", 2, {
        let streamfunction_basis_symbol = streamfunction_basis_symbol.clone();
        move |args| add_indices(&streamfunction_basis_symbol, [&args[0], &args[1]])
    });
    doc.operator("integrate_domain", 1, {
        let x = x.clone();
        move |args| Expr::definite_integral(Expr::integer(-1), Expr::integer(1), &args[0], &x)
    });
    doc.operator("temperature_function_differentiated", 2, {
        let phys_temperature_symbol = phys_temperature_symbol.clone();
        move |args| {
            Expr::function(
                differentiate(&phys_temperature_symbol, &args[0]),
                &args[1..],
            )
        }
    });
    doc.operator("temperature_basis_function_differentiated", 3, {
        let temperature_basis_symbol = temperature_basis_symbol.clone();
        move |args| {
            Expr::function(
                differentiate(
                    &add_wavenumber(&temperature_basis_symbol, &args[0]),
                    &args[1],
                ),
                &args[2..],
            )
        }
    });
    doc.operator("streamfunction_function_differentiated", 2, {
        let phys_streamfunction_symbol = phys_streamfunction_symbol.clone();
        move |args| {
            Expr::function(
                differentiate(&phys_streamfunction_symbol, &args[0]),
                &args[1..],
            )
        }
    });
    doc.operator("streamfunction_basis_function_differentiated", 3, {
        let streamfunction_basis_symbol = streamfunction_basis_symbol.clone();
        move |args| {
            Expr::function(
                differentiate(
                    &add_wavenumber(&streamfunction_basis_symbol, &args[0]),
                    &args[1],
                ),
                &args[2..],
            )
        }
    });
    let arbitrary_variable_symbol = doc.symbol("arbitrary_variable_symbol", r"\zeta");
    doc.operator("arbitrary_variable", 1, {
        move |args| Expr::subscript(&arbitrary_variable_symbol, &args[0])
    });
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
