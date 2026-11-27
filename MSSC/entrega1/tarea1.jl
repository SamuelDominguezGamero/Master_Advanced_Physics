#!/usr/bin/env -S julia --project=. --threads auto

hilos_asignados = Threads.nthreads()
hilos_totales   = Sys.CPU_THREADS

println("Ejecutando con $(Threads.nthreads()) / $(Sys.CPU_THREADS) hilos del procesador.")

using Random
using SpecialFunctions
using Statistics

"""
    estimar_pi_mc(N::Int, L::Float64, reps::Int; verbose::Bool=false)

Calcula estimaciones de Pi en 5D mediante Monte Carlo multihilo.
Devuelve: `(buffer_pi, media_pi, std_pi)`
"""
function estimar_pi_mc(N::Int, L::Float64, reps::Int; verbose::Bool=false)
    factorial_2_5 = gamma(3.5)
    r2_max = L * L
    dos_L = 2.0 * L
    
    # Buffer prealocado thread-safe
    buffer_pi = zeros(Float64, reps)
    
    # Distribución paralela sobre las realizaciones (semillas 1:reps)
    Threads.@threads for i in 1:reps
        seed = i
        rng = Xoshiro(seed)
        puntos_dentro = 0
        
        for _ in 1:N
            r2 = 0.0
            @inline for _ in 1:5
                val = (rand(rng) * dos_L) - L
                r2 += val * val
            end
            if r2 < r2_max
                puntos_dentro += 1
            end
        end
        
        ratio = puntos_dentro / N
        buffer_pi[i] = ((32.0 * ratio) * factorial_2_5)^(0.4)
    end
    
    media_pi = mean(buffer_pi)
    std_pi   = std(buffer_pi)
    
    if verbose
        println("Buffer de Pi: ", buffer_pi)
        println("Media: ", media_pi, " ± ", std_pi)
    end
    
    return buffer_pi, media_pi, std_pi
end



# Primera Ejecución, para el ejercicio 1a
println("Primera iteración del experimento") 
buffer_pi_1, media_pi_1, std_pi_1 = estimar_pi_mc(1_000, 1.0, 50; verbose=true)



println("------------------------------------")


# Barrido logarítmico en N
valores_N = sort([10^3, 10^4, 10^5, 10^6, 10^7, 10^8])
L = 1.0
reps = 500
println("Repetición del experimento para varios valores de N")
println("Valores de N utilizados: $valores_N")
println("$reps repeticiones para cada N")


desviaciones = Float64[]
pis          = Float64[]


for N in valores_N
    _, media, sigma = estimar_pi_mc(N, L, reps; verbose=false)
    push!(desviaciones, sigma)
    push!(pis, media)

    println("N = $(rpad(N, 8)) -> std = $sigma")
    println("N = $(rpad(N, 8)) -> pi =  $media")
    


    
end

# Comprobación de ley de escala (Monte Carlo estándar: sigma ~ 1 / sqrt(N))
# En escala log-log, la pendiente debe aproximarse a -0.5:
pendientes = diff(log.(desviaciones)) ./ diff(log.(valores_N))
println("Pendiente log-log estimada: ", mean(pendientes))


# -----------------------------------------------------------------

using Plots

# 1. Ajuste lineal en escala logarítmica: log(sigma) = a + b * log(N)
log_N     = log.(valores_N)
log_sigma = log.(desviaciones)

# Matriz de diseño para mínimos cuadrados [1 log(N)]
X = hcat(ones(length(log_N)), log_N)
beta = X \ log_sigma
ordenada = beta[1]
pendiente = beta[2]

# Recta de ajuste evaluada en los puntos
sigma_ajuste = exp.(ordenada .+ pendiente .* log_N)

# 2. Generacion de la grafica log-log con estilo de publicacion
default(
    fontfamily = "Computer Modern",
    titlefontsize = 11,
    guidefontsize = 10,
    tickfontsize = 9,
    legendfontsize = 8,
    framestyle = :box,
    grid = true,
    gridalpha = 0.25,
    minorgrid = true,
    minorgridalpha = 0.1,
    size = (520, 360),
    dpi = 300
)

p_pi = plot(
    valores_N,
    desviaciones,
    seriestype = :scatter,
    xscale = :log10,
    yscale = :log10,
    label = "Datos MC (reps = $reps)",
    color = "#0072B2",
    marker = :circle,
    markersize = 4.5,
    markerstrokewidth = 0.6,
    xlabel = "Numero de muestras N",
    ylabel = "Desviacion estandar sigma(N)",
    title = "Convergencia Monte Carlo de pi en 5D",
    legend = :topright
)

# Linea del ajuste empirico
plot!(
    p_pi,
    valores_N,
    sigma_ajuste,
    color = "#D55E00",
    linestyle = :dash,
    linewidth = 1.8,
    label = "Ajuste lineal (pendiente = $(round(pendiente, digits=3)))"
)

# Curva de referencia teorica N^(-1/2) anclada al primer punto
sigma_teorica = desviaciones[1] .* sqrt.(valores_N[1] ./ valores_N)
plot!(
    p_pi,
    valores_N,
    sigma_teorica,
    color = :black,
    linestyle = :dot,
    linewidth = 1.4,
    label = "Referencia teorica N^(-1/2)"
)

# Guardar figura
savefig(p_pi, "convergencia_mc_pi_log.pdf")

