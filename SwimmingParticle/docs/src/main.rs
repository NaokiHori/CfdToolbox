mod governing_equation;

use komainu::{Expr, Vocabulary};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut vocabulary = Vocabulary::new();
    vocabulary.symbol("pi", r"\pi");
    vocabulary.symbol("imaginary_unit", "I");
    vocabulary.operator("fraction", 2, |args| Expr::fraction(&args[0], &args[1]));
    vocabulary.operator("sum_over", 2, |args| Expr::sum_over(&args[0], &args[1]));
    vocabulary.operator("total_derivative", 2, |args| {
        Expr::total_derivative(&args[0], &args[1])
    });
    vocabulary.operator("partial_derivative", 2, |args| {
        Expr::partial_derivative(&args[0], &args[1])
    });
    vocabulary.operator("partial_derivative_operator", 2, |args| {
        Expr::partial_derivative_operator(&args[0], &args[1])
    });
    vocabulary.operator("evaluated_at", 3, |args| {
        Expr::evaluated_at(&args[0], &args[1], &args[2])
    });
    vocabulary.operator("closed_line_integral", 2, |args| {
        Expr::closed_line_integral(&args[0], &args[1])
    });
    governing_equation::exec(
        &vocabulary,
        "template/governing_equation.md",
        "output/governing_equation.md",
    )?;
    vocabulary.check_unused()?;
    Ok(())
}
