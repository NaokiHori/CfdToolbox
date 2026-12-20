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
    fourier_symbol: Expr,
    temperature_basis_symbol: Expr,
    streamfunction_basis_symbol: Expr,
}

fn register_common_expressions(vocabulary: &mut Vocabulary) {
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
    let kronecker_delta_symbol = vocabulary.symbol("kronecker_delta_symbol", r"\delta");
    vocabulary.operator("kronecker_delta", 2, {
        let kronecker_delta_symbol = kronecker_delta_symbol.clone();
        move |args| Expr::subscript(&kronecker_delta_symbol, Expr::list([&args[0], &args[1]]))
    });
    let exponential_symbol = vocabulary.symbol("exponential_symbol", r"\exp");
    vocabulary.operator("exponential", 1, {
        move |args| Expr::function(&exponential_symbol, args)
    });
}

fn register_common_expressions_2d(common: &Common, vocabulary: &mut Vocabulary) {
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
    vocabulary.operator("x_basis", 1, {
        let x_basis_symbol = common.fourier_symbol.clone();
        move |args| Expr::subscript(&x_basis_symbol, &args[0])
    });
    vocabulary.operator("temperature_y_basis", 1, {
        let temperature_basis_symbol = common.temperature_basis_symbol.clone();
        move |args| Expr::subscript(&temperature_basis_symbol, &args[0])
    });
    vocabulary.operator("temperature_y_basis_function", 1, {
        let y = common.y.clone();
        let temperature_basis_symbol = common.temperature_basis_symbol.clone();
        move |args| Expr::function(Expr::subscript(&temperature_basis_symbol, &args[0]), [&y])
    });
    vocabulary.operator("temperature_y_basis_differentiated", 2, {
        let temperature_basis_symbol = common.temperature_basis_symbol.clone();
        move |args| {
            Expr::superscript(
                Expr::subscript(&temperature_basis_symbol, &args[0]),
                Expr::paren(&args[1]),
            )
        }
    });
    vocabulary.operator("streamfunction_y_basis", 1, {
        let streamfunction_basis_symbol = common.streamfunction_basis_symbol.clone();
        move |args| Expr::subscript(&streamfunction_basis_symbol, &args[0])
    });
    vocabulary.operator("streamfunction_y_basis_function", 1, {
        let y = common.y.clone();
        let streamfunction_basis_symbol = common.streamfunction_basis_symbol.clone();
        move |args| {
            Expr::function(
                Expr::subscript(&streamfunction_basis_symbol, &args[0]),
                [&y],
            )
        }
    });
    vocabulary.operator("streamfunction_y_basis_differentiated", 2, {
        let streamfunction_basis_symbol = common.streamfunction_basis_symbol.clone();
        move |args| {
            Expr::superscript(
                Expr::subscript(&streamfunction_basis_symbol, &args[0]),
                Expr::paren(&args[1]),
            )
        }
    });
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut vocabulary = Vocabulary::new();
    let mut vocabulary_2d = Vocabulary::new();
    let common = Common {
        time: vocabulary.symbol("time", "t"),
        x: vocabulary.symbol("x", "x"),
        y: vocabulary.symbol("y", "y"),
        phys_temperature_symbol: vocabulary.symbol("phys_temperature_symbol", "T"),
        phys_streamfunction_symbol: vocabulary.symbol("phys_streamfunction_symbol", r"\psi"),
        spec_temperature_symbol: vocabulary.symbol("spec_temperature_symbol", r"\tau"),
        spec_streamfunction_symbol: vocabulary.symbol("spec_streamfunction_symbol", r"\phi"),
        fourier_symbol: vocabulary.symbol("fourier_symbol", "F"),
        temperature_basis_symbol: vocabulary.symbol("temperature_basis_symbol", "Q"),
        streamfunction_basis_symbol: vocabulary.symbol("streamfunction_basis_symbol", "R"),
    };
    register_common_expressions(&mut vocabulary);
    fourier_series::exec(
        &common,
        &vocabulary,
        "template/fourier_series.md",
        "output/fourier_series.md",
    )?;
    legendre_polynomials::exec(
        &common,
        &vocabulary,
        "template/legendre_polynomials.md",
        "output/legendre_polynomials.md",
    )?;
    register_common_expressions_2d(&common, &mut vocabulary_2d);
    governing_equations::exec(
        &common,
        &vocabulary,
        &vocabulary_2d,
        "template/governing_equations.md",
        "output/governing_equations.md",
    )?;
    numerical_methods::exec(
        &common,
        &vocabulary,
        &vocabulary_2d,
        "template/numerical_methods.md",
        "output/numerical_methods.md",
    )?;
    conservation::exec(
        &common,
        &vocabulary,
        &vocabulary_2d,
        "template/conservation.md",
        "output/conservation.md",
    )?;
    metrics::exec(
        &common,
        &vocabulary,
        &vocabulary_2d,
        "template/metrics.md",
        "output/metrics.md",
    )?;
    vocabulary.check_unused()?;
    Ok(())
}
