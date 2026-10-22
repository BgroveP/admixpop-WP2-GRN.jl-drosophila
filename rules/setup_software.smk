
rule setup_julia:
    output:
        "Project.toml"
    input:
        package_setup = "src/setup.jl"
    shell:
        "julia --project=. {input.package_setup}"
