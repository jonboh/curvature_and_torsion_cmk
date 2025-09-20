using Makie;
Makie.set_theme!(merge(Makie.theme_dark(), Theme(fontsize = 35)))
using GLMakie;
using Symbolics
using LinearAlgebra
# %%
@variables s
x(s) = sin(2.5 * s) * 1.2
y(s) = cos(7 * s) * exp(-1 * s)
r = [x(s) y(s)]
drds = Symbolics.derivative(r, s)
tangent_norm = drds / sqrt(sum(abs2, drds))
dTds = Symbolics.derivative(tangent_norm, s)
kappa = norm(dTds)
kappa = eval(build_function(kappa, s))
r = eval(build_function(r, s)[1])
drds = eval(build_function(drds, s)[1])
T = eval(build_function(tangent_norm, s)[1])
dTds = eval(build_function(dTds, s)[1])


# %%
x_ = -0.1:0.01:1;
r_ = vcat([r(s) for s in x_]...);
T_ = vcat([T(s) for s in x_]...);
dTds_ = vcat([dTds(s) for s in x_]...);
# T_ /= 20 # scaling for plotting
kappa_ = vcat([kappa(s) for s in x_]...);
N_ = vcat([dTds(s) for s in x_]...) ./ kappa_;

# various checks
@assert all(isapprox.(norm.(eachrow(T_)), 1.0))
@assert all(isapprox.(norm.(eachrow(N_)), 1.0))


# %%
function curvature_2d_case(plot_tangent::Bool, plot_normal::Bool, plot_principal_normal::Bool, plot_curvature::Bool)
    colormap = :lighttest
    t_arrow_scaling = 0.25
    n_arrow_scaling = 0.125
    nraw_arrow_scaling = 0.025
    arrow_idx = 1:3:size(r_, 1)
    fig = Figure()
    ax1 = Axis(fig[1, 1], title = "Curve", ylabel = "y", xlabel = "x", titlefont = :bold, limits = ((-0.8, 1.3), (-0.8, 1.3)))
    if plot_principal_normal
        arrows!(ax1, r_[arrow_idx, 1], r_[arrow_idx, 2], N_[arrow_idx, 1] * n_arrow_scaling, N_[arrow_idx, 2] * n_arrow_scaling, linewidth = 3, color = (:white, 0.5), label = L"N(s)= \frac{1}{\kappa} \frac{dT}{ds}")
    end
    if plot_normal
        arrows!(ax1, r_[arrow_idx, 1], r_[arrow_idx, 2], dTds_[arrow_idx, 1] * nraw_arrow_scaling, dTds_[arrow_idx, 2] * nraw_arrow_scaling, linewidth = 3, color = (:white, 0.5), label = L"\frac{dT}{ds}")
    end
    if plot_tangent
        arrows!(ax1, r_[arrow_idx, 1], r_[arrow_idx, 2], T_[arrow_idx, 1] * t_arrow_scaling, T_[arrow_idx, 2] * t_arrow_scaling, linewidth = 3, color = (:orange, 0.5), label = L"T(s)= \frac{1}{|dr/ds|}\frac{dr}{ds}", transparency = true)
    end
    lines!(ax1, r_, color = 1:size(r_, 1), colormap = colormap, linewidth = 5, label = L"r(s) = [x(s) y(s)]" => (; linecolor = :violet))
    axislegend(ax1; position = :lb)
    ax1.aspect = 1.0
    kappa_latex = L"\kappa(s)=\left|\frac{dT}{ds}\right|"
    if plot_curvature
        ax2 = Axis(fig[2, 1], title = "Principal Curvature", ylabel = kappa_latex, xlabel = "s", titlefont = :bold)
        # ax2 = Axis(fig[2, 1])
        lines!(ax2, [x_ kappa_], color = 1:size(kappa_, 1), colormap = colormap, linewidth = 5, label = kappa_latex => (; linecolor = :violet))
        axislegend(ax2; position = :lb)
    end
    return fig
end
# %%
fig = curvature_2d_case(false, false, false, false)
save("curve2d.png", fig)
# %%
fig = curvature_2d_case(false, false, false, true)
save("curvature_2d.png", fig)

# %%
fig = curvature_2d_case(true, false, false, true)
save("curvature_2d_tangent.png", fig)
# %%
fig = curvature_2d_case(true, true, false, true)
save("curvature_2d_tangent_normal.png", fig)


# %% 3d Case
@variables s
x(s) = sin(5 * s) * 1.2
y(s) = cos(15 * s) * exp(-0.5 * s) / 1.25
z(s) = cos(3 * s)
r = [x(s) y(s) z(s)]
drds = Symbolics.derivative(r, s)
Tsym = drds / sqrt(sum(abs2, drds))
dTds = Symbolics.derivative(Tsym, s)
kappa = norm(dTds)
Nsym = dTds / kappa
Bsym = Symbolics.cross(vec(Tsym), vec(dTds)) / kappa
dBds = Symbolics.derivative(Bsym, s)

r = eval(build_function(r, s)[1])
drds = eval(build_function(drds, s)[1])
T = eval(build_function(Tsym, s)[1])
N = eval(build_function(Nsym, s)[1])
dTds = eval(build_function(dTds, s)[1])
kappa = eval(build_function(kappa, s))
B = eval(build_function(Bsym, s)[1])
dBds = eval(build_function(dBds, s)[1])

x_ = -0.1:0.01:0.7;
r_ = vcat([r(s) for s in x_]...);
T_ = vcat([T(s) for s in x_]...);
dTds_ = vcat([dTds(s) for s in x_]...);
# T_ /= 20 # scaling for plotting
kappa_ = vcat([kappa(s) for s in x_]...);
N_ = vcat([N(s) for s in x_]...);
B_ = vcat([B(s)' for s in x_]...);
dBds_ = vcat([dBds(s)' for s in x_]...);
tau_ = norm.(eachrow(dBds_)) ./ norm.(eachrow(N_));
# %%

function curvature_3d_case(plot_tangent::Bool, plot_normal::Bool, plot_principal_normal::Bool, plot_binormal::Bool, plot_curvature::Bool, plot_torsion::Bool)
    colormap = :lighttest
    t_arrow_scaling = 0.25
    n_arrow_scaling = 0.125
    nraw_arrow_scaling = 0.025
    arrow_idx = 1:3:size(r_, 1)
    fig = Figure()
    ax1 = Axis3(fig[1, 2], title = "Curve", ylabel = "y", xlabel = "x", titlefont = :bold, limits = ((-0.8, 1.3), (-0.8, 1.3), (-0.8, 1.3)))
    if plot_binormal
        arrows!(
            ax1, r_[arrow_idx, 1], r_[arrow_idx, 2], r_[arrow_idx, 3],
            B_[arrow_idx, 1] * t_arrow_scaling, B_[arrow_idx, 2] * t_arrow_scaling, B_[arrow_idx, 3] * t_arrow_scaling,
            arrowsize = 0.05,
            color = (:cyan, 0.4), label = L"B(s) = T(s) \times N(s)",
        )
    end
    if plot_principal_normal
        arrows!(
            ax1, r_[arrow_idx, 1], r_[arrow_idx, 2], r_[arrow_idx, 3],
            N_[arrow_idx, 1] * n_arrow_scaling, N_[arrow_idx, 2] * n_arrow_scaling, N_[arrow_idx, 3] * n_arrow_scaling,
            arrowsize = 0.05,
            color = (:white, 0.5), label = L"N(s)= \frac{1}{\kappa} \frac{dT}{ds}"
        )
    end
    # # Raw Normal
    if plot_normal
        arrows!(
            ax1, r_[arrow_idx, 1], r_[arrow_idx, 2], r_[arrow_idx, 3],
            dTds_[arrow_idx, 1] * nraw_arrow_scaling, dTds_[arrow_idx, 2] * nraw_arrow_scaling, dTds_[arrow_idx, 3] * nraw_arrow_scaling,
            arrowsize = 0.05,
            color = (:white, 0.5), label = L"\frac{dT}{ds}"
        )
    end
    # Tangent(normalized)
    if plot_tangent
        arrows!(
            ax1, r_[arrow_idx, 1], r_[arrow_idx, 2], r_[arrow_idx, 3],
            T_[arrow_idx, 1] * t_arrow_scaling, T_[arrow_idx, 2] * t_arrow_scaling, T_[arrow_idx, 3] * t_arrow_scaling,
            arrowsize = 0.05,
            color = (:orange, 0.4), label = L"T(s)= \frac{1}{|dr/ds|}\frac{dr}{ds}",
            transparency = true
        )
    end
    lines!(ax1, r_, color = 1:size(r_, 1), colormap = colormap, linewidth = 5, label = L"r(s) = [x(s) y(s) z(s)]" => (; linecolor = :violet))
    legend = Legend(fig[1, 1], ax1)  # Place legend in column 1

    if plot_curvature
        kappa_latex = L"\kappa(s)=\left|\frac{dT}{ds}\right|"
        ax2 = Axis(fig[2, 1:2], title = "Principal Curvature", ylabel = kappa_latex, xlabel = "s", titlefont = :bold)
        # ax2 = Axis(fig[2, 1])
        lines!(ax2, [x_ kappa_], color = 1:size(kappa_, 1), colormap = colormap, linewidth = 5, label = kappa_latex => (; linecolor = :violet))
        legend = axislegend(ax2; position = :lt)
    end
    if plot_torsion
        tau_latex = L"\tau(s)=\left|\frac{dB}{ds}\right|"
        ax2 = Axis(fig[2, 1:2], title = "Torsion", ylabel = tau_latex, xlabel = "s", titlefont = :bold)
        lines!(ax2, [x_ tau_], color = 1:size(tau_, 1), colormap = colormap, linewidth = 5, label = tau_latex => (; linecolor = :violet))
        legend = axislegend(ax2; position = :lt)
    end
    return fig
end

# %%
fig = curvature_3d_case(false, false, false, false, false, false)
save("curve3d.png", fig)
# %%
fig = curvature_3d_case(true, true, false, false, true, false)
save("curvature_3d.png", fig)
# %%
fig = curvature_3d_case(true, false, true, true, false, true)
save("torsion_3d.png", fig)

# %% 3d Case in a plane
@variables s
x(s) = sin(5 * s) * 1.2
y(s) = cos(15 * s) * exp(-0.5 * s) / 1.25
z(s) = 0
r = [x(s) y(s) z(s)]
drds = Symbolics.derivative(r, s)
Tsym = drds / sqrt(sum(abs2, drds))
dTds = Symbolics.derivative(Tsym, s)
kappa = norm(dTds)
Nsym = dTds / kappa
Bsym = Symbolics.cross(vec(Tsym), vec(dTds)) / kappa
dBds = Symbolics.derivative(Bsym, s)

r = eval(build_function(r, s)[1])
drds = eval(build_function(drds, s)[1])
T = eval(build_function(Tsym, s)[1])
N = eval(build_function(Nsym, s)[1])
dTds = eval(build_function(dTds, s)[1])
kappa = eval(build_function(kappa, s))
B = eval(build_function(Bsym, s)[1])
dBds = eval(build_function(dBds, s)[1])

x_ = -0.1:0.01:0.7;
r_ = vcat([r(s) for s in x_]...);
T_ = vcat([T(s) for s in x_]...);
dTds_ = vcat([dTds(s) for s in x_]...);
# T_ /= 20 # scaling for plotting
kappa_ = vcat([kappa(s) for s in x_]...);
N_ = vcat([N(s) for s in x_]...);
B_ = vcat([B(s)' for s in x_]...);
dBds_ = vcat([dBds(s)' for s in x_]...);
tau_ = norm.(eachrow(dBds_));

fig = curvature_3d_case(false, false, false, false, true, false)
save("curvature_plane_3d.png", fig)
# %%
