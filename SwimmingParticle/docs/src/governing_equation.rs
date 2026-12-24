use komainu::{Document, Expr, Vocabulary};

pub fn exec(
    vocabulary: &Vocabulary,
    input: &str,
    output: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    let template = std::fs::read_to_string(input)?;
    let mut doc = Document::new(template);
    doc.import(vocabulary);
    doc.symbol("reynolds_number", r"\mathrm{Re}");
    doc.symbol("peclet_number", r"\mathrm{Pe}");
    let exponential_symbol = doc.symbol("exponential_symbol", r"\exp");
    doc.operator("exponential", 1, {
        let exponential_symbol = exponential_symbol.clone();
        move |args| Expr::function(&exponential_symbol, args)
    });
    let dimensional_marker = doc.symbol("dimensional_marker", r"\prime");
    doc.operator("dimensional", 1, {
        let dimensional_marker = dimensional_marker.clone();
        move |args| Expr::superscript(&args[0], &dimensional_marker)
    });
    doc.symbol("i", "i");
    doc.symbol("j", "j");
    doc.symbol("k", "k");
    doc.symbol("l", "l");
    let levi_civita_symbol = doc.symbol("levi_civita_symbol", r"\epsilon");
    doc.operator("levi_civita", 3, {
        let levi_civita_symbol = levi_civita_symbol.clone();
        move |args| Expr::subscript(&levi_civita_symbol, &args[0] * &args[1] * &args[2])
    });
    doc.symbol("quantity", "q");
    doc.symbol("time", "t");
    doc.symbol("radial", "r");
    doc.symbol("azimuthal", r"\theta");
    doc.symbol("density", r"\rho");
    doc.symbol("dynamic_viscosity", r"\mu");
    doc.symbol("diffusivity", "D");
    doc.symbol("pressure", "p");
    doc.symbol("concentration", "c");
    doc.symbol("emission_rate", "E");
    doc.symbol("mobility", "M");
    doc.symbol("particle_radius", "a");
    doc.symbol("particle_surface_line", "l");
    doc.symbol("domain_radius", "R");
    let radius_vector_symbol = doc.symbol("radius_vector_symbol", "r");
    doc.operator("radius_vector", 1, {
        let radius_vector_symbol = radius_vector_symbol.clone();
        move |args| Expr::subscript(&radius_vector_symbol, &args[0])
    });
    let position_symbol = doc.symbol("position_symbol", "x");
    doc.operator("position", 1, {
        let position_symbol = position_symbol.clone();
        move |args| Expr::subscript(&position_symbol, &args[0])
    });
    let velocity_symbol = doc.symbol("velocity_symbol", "u");
    doc.operator("velocity", 1, {
        let velocity_symbol = velocity_symbol.clone();
        move |args| Expr::subscript(&velocity_symbol, &args[0])
    });
    let particle_velocity_symbol = doc.symbol("particle_velocity_symbol", "U");
    doc.operator("particle_velocity", 1, {
        let particle_velocity_symbol = particle_velocity_symbol.clone();
        move |args| Expr::subscript(&particle_velocity_symbol, &args[0])
    });
    let particle_rotational_velocity_symbol =
        doc.symbol("particle_rotational_velocity_symbol", r"\Omega");
    doc.operator("particle_rotational_velocity", 1, {
        let particle_rotational_velocity_symbol = particle_rotational_velocity_symbol.clone();
        move |args| Expr::subscript(&particle_rotational_velocity_symbol, &args[0])
    });
    let particle_surface_normal_symbol = doc.symbol("particle_surface_normal_symbol", "n");
    doc.operator("particle_surface_normal", 1, {
        let particle_surface_normal_symbol = particle_surface_normal_symbol.clone();
        move |args| Expr::subscript(&particle_surface_normal_symbol, &args[0])
    });
    let cauchy_stress_tensor_symbol = doc.symbol("cauchy_stress_tensor_symbol", r"\sigma");
    doc.operator("cauchy_stress_tensor", 2, {
        let cauchy_stress_tensor_symbol = cauchy_stress_tensor_symbol.clone();
        move |args| Expr::subscript(&cauchy_stress_tensor_symbol, &args[0] * &args[1])
    });
    let phys_streamfunction_symbol = doc.symbol("phys_streamfunction_symbol", r"\psi");
    doc.operator("phys_streamfunction_function", 3, {
        let phys_streamfunction_symbol = phys_streamfunction_symbol.clone();
        move |args| Expr::function(&phys_streamfunction_symbol, args)
    });
    let spec_streamfunction_symbol = doc.symbol("spec_streamfunction_symbol", r"\Psi");
    doc.operator("spec_streamfunction", 1, {
        let spec_streamfunction_symbol = spec_streamfunction_symbol.clone();
        move |args| Expr::subscript(&spec_streamfunction_symbol, &args[0])
    });
    doc.operator("spec_streamfunction_function", 3, {
        let spec_streamfunction_symbol = spec_streamfunction_symbol.clone();
        move |args| {
            Expr::function(
                Expr::subscript(&spec_streamfunction_symbol, &args[0]),
                &args[1..],
            )
        }
    });
    let markdown = doc.render()?;
    std::fs::write(output, markdown)?;
    Ok(())
}
