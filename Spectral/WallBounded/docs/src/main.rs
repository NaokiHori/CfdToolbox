mod conservation;
mod fourier_series;
mod governing_equations;
mod legendre_polynomials;
mod metrics;
mod numerical_methods;

use komainu::{Expr, Vocabulary};

struct Common {
    time: Expr,
    x: Expr,
    y: Expr,
    phys_temperature_symbol: Expr,
    phys_streamfunction_symbol: Expr,
    spec_temperature_symbol: Expr,
    spec_streamfunction_symbol: Expr,
}

fn register_common_expressions(common: &Common, vocabulary: &mut Vocabulary) {
    // constants
    vocabulary.symbol("pi", r"\pi");
    vocabulary.symbol("imaginary_unit", "i");
    // physical parameters
    vocabulary.symbol("momentum_diffusivity", r"\nu");
    vocabulary.symbol("temperature_diffusivity", r"\kappa");
    // other parameters
    vocabulary.symbol("x_length", "L_x");
    vocabulary.symbol("y_length", "L_y");
    vocabulary.symbol("original_temperature_symbol", r"T^{\prime}");
    vocabulary.symbol("original_temperature_difference", r"\Delta T^{\prime}");
    let velocity_symbol = vocabulary.symbol("velocity_symbol", "u");
    vocabulary.operator("velocity", 1, {
        let velocity_symbol = velocity_symbol.clone();
        move |args| Expr::subscript(&velocity_symbol, &args[0])
    });
    // indices
    vocabulary.symbol("k", "k");
    vocabulary.symbol("l", "l");
    vocabulary.symbol("m", "m");
    vocabulary.symbol("n", "n");
    // common operators
    let difference_symbol = vocabulary.symbol("difference_symbol", r"\Delta");
    vocabulary.operator("difference", 1, {
        let difference_symbol = difference_symbol.clone();
        move |args| &difference_symbol * &args[0]
    });
    vocabulary.operator("fraction", 2, |args| Expr::fraction(&args[0], &args[1]));
    vocabulary.operator("total_derivative", 2, |args| {
        Expr::total_derivative(&args[0], &args[1])
    });
    vocabulary.operator("partial_derivative", 2, |args| {
        Expr::partial_derivative(&args[0], &args[1])
    });
    vocabulary.operator("partial_derivative_operator", 2, |args| {
        Expr::partial_derivative_operator(&args[0], &args[1])
    });
    vocabulary.operator("sum_over", 2, |args| Expr::sum_over(&args[0], &args[1]));
    vocabulary.operator("inner_product", 2, |args| {
        Expr::angle(Expr::list([&args[0], &args[1]]))
    });
    vocabulary.operator("indefinite_integral", 2, |args| {
        Expr::indefinite_integral(&args[0], &args[1])
    });
    let conjugate_symbol = vocabulary.symbol("conjugate_symbol", "*");
    vocabulary.operator("conjugate", 1, {
        move |args| Expr::superscript(&args[0], &conjugate_symbol)
    });
    let laplacian_symbol = vocabulary.symbol("laplacian_symbol", r"\nabla^2");
    vocabulary.operator("laplacian", 1, {
        let laplacian_symbol = laplacian_symbol.clone();
        move |args| &laplacian_symbol * &args[0]
    });
    // field
    vocabulary.operator("spec_temperature", 2, {
        let spec_temperature_symbol = common.spec_temperature_symbol.clone();
        move |args| Expr::subscript(&spec_temperature_symbol, Expr::list([&args[0], &args[1]]))
    });
    vocabulary.operator("spec_temperature_function", 2, {
        let time = common.time.clone();
        let spec_temperature_symbol = common.spec_temperature_symbol.clone();
        move |args| {
            Expr::function(
                Expr::subscript(&spec_temperature_symbol, Expr::list([&args[0], &args[1]])),
                [&time],
            )
        }
    });
    vocabulary.operator("spec_streamfunction", 2, {
        let spec_streamfunction_symbol = common.spec_streamfunction_symbol.clone();
        move |args| {
            Expr::subscript(
                &spec_streamfunction_symbol,
                Expr::list([&args[0], &args[1]]),
            )
        }
    });
    vocabulary.operator("spec_streamfunction_function", 2, {
        let time = common.time.clone();
        let spec_streamfunction_symbol = common.spec_streamfunction_symbol.clone();
        move |args| {
            Expr::function(
                Expr::subscript(
                    &spec_streamfunction_symbol,
                    Expr::list([&args[0], &args[1]]),
                ),
                [&time],
            )
        }
    });
    let advective_terms_symbol = vocabulary.symbol("advective_terms_symbol", "N");
    vocabulary.operator("temperature_advective_terms", 2, {
        let advective_terms_symbol = advective_terms_symbol.clone();
        let spec_temperature_symbol = common.spec_temperature_symbol.clone();
        move |args| {
            Expr::subscript(
                Expr::paren(Expr::subscript(
                    &advective_terms_symbol,
                    &spec_temperature_symbol,
                )),
                Expr::list(args),
            )
        }
    });
    vocabulary.operator("streamfunction_advective_terms", 2, {
        let advective_terms_symbol = advective_terms_symbol.clone();
        let spec_streamfunction_symbol = common.spec_streamfunction_symbol.clone();
        move |args| {
            Expr::subscript(
                Expr::paren(Expr::subscript(
                    &advective_terms_symbol,
                    &spec_streamfunction_symbol,
                )),
                Expr::list(args),
            )
        }
    });
    // basis functions
    let x_basis_symbol = vocabulary.symbol("x_basis_symbol", "F");
    vocabulary.operator("x_basis", 1, {
        let x_basis_symbol = x_basis_symbol.clone();
        move |args| Expr::subscript(&x_basis_symbol, &args[0])
    });
    let temperature_y_basis_symbol = vocabulary.symbol("temperature_y_basis_symbol", "Q");
    vocabulary.operator("temperature_y_basis", 1, {
        let temperature_y_basis_symbol = temperature_y_basis_symbol.clone();
        move |args| Expr::subscript(&temperature_y_basis_symbol, &args[0])
    });
    vocabulary.operator("temperature_y_basis_function", 1, {
        let y = common.y.clone();
        let temperature_y_basis_symbol = temperature_y_basis_symbol.clone();
        move |args| Expr::function(Expr::subscript(&temperature_y_basis_symbol, &args[0]), [&y])
    });
    vocabulary.operator("temperature_y_basis_differentiated", 2, {
        let temperature_y_basis_symbol = temperature_y_basis_symbol.clone();
        move |args| {
            Expr::superscript(
                Expr::subscript(&temperature_y_basis_symbol, &args[0]),
                Expr::paren(&args[1]),
            )
        }
    });
    let streamfunction_y_basis_symbol = vocabulary.symbol("streamfunction_y_basis_symbol", "R");
    vocabulary.operator("streamfunction_y_basis", 1, {
        let streamfunction_y_basis_symbol = streamfunction_y_basis_symbol.clone();
        move |args| Expr::subscript(&streamfunction_y_basis_symbol, &args[0])
    });
    vocabulary.operator("streamfunction_y_basis_function", 1, {
        let y = common.y.clone();
        let streamfunction_y_basis_symbol = streamfunction_y_basis_symbol.clone();
        move |args| {
            Expr::function(
                Expr::subscript(&streamfunction_y_basis_symbol, &args[0]),
                [&y],
            )
        }
    });
    vocabulary.operator("streamfunction_y_basis_differentiated", 2, {
        let streamfunction_y_basis_symbol = streamfunction_y_basis_symbol.clone();
        move |args| {
            Expr::superscript(
                Expr::subscript(&streamfunction_y_basis_symbol, &args[0]),
                Expr::paren(&args[1]),
            )
        }
    });
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut vocabulary = Vocabulary::new();
    let common = Common {
        time: vocabulary.symbol("time", "t"),
        x: vocabulary.symbol("x", "x"),
        y: vocabulary.symbol("y", "y"),
        phys_temperature_symbol: vocabulary.symbol("phys_temperature_symbol", "T"),
        phys_streamfunction_symbol: vocabulary.symbol("phys_streamfunction_symbol", r"\psi"),
        spec_temperature_symbol: vocabulary.symbol("spec_temperature_symbol", r"\tau"),
        spec_streamfunction_symbol: vocabulary.symbol("spec_streamfunction_symbol", r"\phi"),
    };
    register_common_expressions(&common, &mut vocabulary);
    legendre_polynomials::exec(
        &common,
        "template/legendre_polynomials.md",
        "output/legendre_polynomials.md",
    )?;
    governing_equations::exec(
        &vocabulary,
        &common,
        "template/governing_equations.md",
        "output/governing_equations.md",
    )?;
    numerical_methods::exec(
        &vocabulary,
        &common,
        "template/numerical_methods.md",
        "output/numerical_methods.md",
    )?;
    conservation::exec(
        &vocabulary,
        &common,
        "template/conservation.md",
        "output/conservation.md",
    )?;
    fourier_series::exec(
        &vocabulary,
        "template/fourier_series.md",
        "output/fourier_series.md",
    )?;
    metrics::exec(
        &vocabulary,
        &common,
        "template/metrics.md",
        "output/metrics.md",
    )?;
    vocabulary.check_unused()?;
    Ok(())
}
