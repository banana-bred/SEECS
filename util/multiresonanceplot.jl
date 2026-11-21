using Plots
using DelimitedFiles

const USAGE = """


julia multiresonanceplot.jl [-o outfile.png] [--units U] energies.dat [energies2.dat ...]

Scatter plots of complex energies [Re(E), Im(E)] of one of more SEECS ECS runs.
Energy units are read from file headers, converted to units U for plotting.
Default output: none
"""

function collect_files(args)
  args isa AbstractString && (args = [args])
  isempty(args) && error("Must supply at least one file\n\n" * USAGE)
  files = String[]
  for arg in args
    isdir(arg) && error("Must supply files, not directories.")
    isfile(arg) || error("Argument $arg is not a file.")
    push!(files, arg)
  end
  return files
end

function read_units(path :: AbstractString)
  for line in eachline(path)
    startswith(line, "#") || break
    m = match(r"energy units:\s*(\S+)", line)
    m === nothing || return lowercase(m.captures[1])
  end
  return nothing
end

function read_energies(path :: AbstractString)
  data = readdlm(path; comments=true, comment_char='#')
  ncols = size(data, 2)
  if ncols == 3
    error("Data at $path is formatted as bound states (ncols = $ncols). No plot to make.")
  elseif ncols != 5
    error("Data at $path is formatted in some unknown way. Was expecting 5 columns, got $ncols. Make sure it's actually an energies file.")
  end
  reals = Float64.(data[:,2])
  imags = Float64.(data[:,3])
  return reals, imags
end

pathlabel(path) = splitext(basename(path))[1]

const E2AU = Dict("hartree" => 1.0, "au" => 1.0, "ev" => 1/27.211386245981, "invcm" => 1/219474.63136314, "rydberg" => 0.5)
function energy_factor(unit)
  haskey(E2AU, unit) ||
    error("Unknown energy unit '$unit'. Try one of $(join(sort(collect(keys(E2AU))), ", "))")
  return E2AU[unit]
end
const UNIT_LABELS = Dict("ev" => "eV", "invcm" => "cm⁻¹", "hartree" => "Eh", "au" => "Eh", "rydberg" => "Ry")

function plot_energies(
      files
    ; outfile = nothing
    , units   = nothing
    , kwargs...
  )
  files = collect_files(files)

  # -- consistent energy units
  file_units = [something(read_units(f), "hartree") for f in files]
  unit = units === nothing ? first(file_units) : lowercase(units)
  label = " [$(get(UNIT_LABELS, unit, unit))]"
  factors = energy_factor.(file_units) ./ energy_factor(unit)
  for (f,u) in zip(files, file_units)
    u == unit || println("Converting $f from $u to $unit")
  end

  isempty(files) && error("No files to plot.")
  default(
    ; xlabel = "Re(E)" * label
    , ylabel = "Im(E)" * label
    , title = "SEECS complex energy spectrum"
    , legend = :best
    , framestyle = :box
    , markerstrokewidth = 0.3
    , markersize = 4
    , size = (1000, 700)
    , alpha = 0.8
    , dpi = 300
  )
  p=plot()
  for (f,c) in zip(files, factors)
    r,i = read_energies(f)
    scatter!(p, c.*r, c.*i; label=pathlabel(f), kwargs...)
  end
  hline!(p, [0.0];  label=false, linestyle=:dash,  alpha=0.7, color=:black)
  if outfile !== nothing  
    savefig(p, outfile)
    println("Wrote plot to $outfile")
  end
  return p
end

function main(args = ARGS)
  args = copy(args)
  any(a -> a in ("-h", "--help"), args) && (print(USAGE); return nothing)
  outfile = "energies.png"
  i = findfirst(a -> a in ("-o", "--out"), args)
  if i !== nothing
    i < length(args) || error("$(args[i]) needs a file name\n\n" * USAGE)
    outfile = args[i+1]
    deleteat!(args, i:i+1)
  end
  units = nothing
  i = findfirst(==("--units"), args)
  if i !== nothing
    i < length(args) || error("--units needs a unit\n\n" * USAGE)
    units = args[i+1]
    deleteat!(args, i:i+1)
  end
  plot_energies(args; outfile, units)
end

if abspath(PROGRAM_FILE) == @__FILE__
  main()
end
