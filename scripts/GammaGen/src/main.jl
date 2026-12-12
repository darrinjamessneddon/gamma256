using Pkg
Pkg.activate(@__DIR__)

function main(arg = ARGS)
    println!("Hello from main.jl!
    Args: ", args)
end
if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
