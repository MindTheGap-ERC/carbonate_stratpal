module Plot
import CairoMakie
using CarboKitten.Algorithms: skeleton
import CarboKitten.Visualization: summary_plot, sediment_profile, sediment_profile!, production_curve!
using CarboKitten.Export: Header, Data, DataSlice, read_header, read_volume, read_slice, group_datasets
using CarboKitten.Utility: in_units_of
using CarboKitten.Output.Abstract: stratigraphic_column
using HDF5
using Unitful
using CarboKitten.BoundaryTrait
using CarboKitten.Stencil: convolution
using CairoMakie
import CairoMakie


const na = [CartesianIndex()]

const sampl_loc = [3, 7.5, 10.5, 12, 18]u"km"
const st_div = 0.25u"Myr":0.5u"Myr":3.75u"Myr"
const st_labels = ["TST1", "HST1", "RST1", "LST1", "TST2", "HST2", "RST2", "LST2", "TST3"]
const st_pos = [0.125u"Myr", 0.5u"Myr":0.5u"Myr":3.5u"Myr"..., 3.875u"Myr"]
const pos_linestyle=:dash   # sampling locations dashed, systems tract boundaries solid
const pos_color=:black

# Figure settings following the Paleobiology Electronic Figure Guidelines
# (1 col = 9 cm, 2 col = 18 cm, max height 24 cm, sans serif >= 8 pt,
# lines >= 0.3 pt, vector PDF with embedded fonts, names Fig<N>_<1|2>col.pdf).
# Figures are drawn at their final size: 1 Makie unit = 1 pt (saved with pt_per_unit = 1)
const cm = 72 / 2.54           # pt per cm
const pab_width = Dict(1 => 9cm, 2 => 18cm)
const pab_max_h = 24cm
const lw_main = 1.0            # data lines [pt]
const lw_loc = 0.75            # sampling locations [pt]
const lw_ref = 0.6             # coeval lines / systems tract boundaries [pt]
const lw_unconf = 0.5          # unconformities [pt]
const lw_sealevel = 1.0        # sea level in profiles [pt]
const raster_ppu = 4           # rasterization (px per pt) for meshes and heatmaps in PDFs, ~290 dpi
const pos_linewidth = lw_loc

# font lookup by name ("Arial Bold") can resolve to Arial Rounded MT Bold, so use
# the font file directly where it is known
const arial_bold = let f = joinpath(get(ENV, "WINDIR", "C:/Windows"), "Fonts", "arialbd.ttf")
    isfile(f) ? f : "Arial Bold"
end

const pab_theme = Theme(
    fontsize = 8,
    fonts = (regular = "Arial", bold = arial_bold),
    figure_padding = 4,
    backgroundcolor = :white,
    Axis = (titlefont = :regular, titlesize = 9,
            xgridvisible = false, ygridvisible = false,
            spinewidth = 0.5, xtickwidth = 0.5, ytickwidth = 0.5,
            topspinevisible = false, rightspinevisible = false),
    Axis3 = (titlefont = :regular, titlesize = 9),
    Lines = (linewidth = lw_main,),
    LineSegments = (linewidth = lw_main,),
    Text = (fontsize = 8,),
    Colorbar = (spinewidth = 0.5, tickwidth = 0.5, size = 8),
    Legend = (framewidth = 0.5, backgroundcolor = :white),
)

# panel label: bold, 10 pt, upper left corner of the panel at fig[rows, cols]
panel_label!(fig, rows, cols, txt) = Label(fig[rows, cols, TopLeft()], txt;
    fontsize = 10, font = :bold, padding = (0, 6, 4, 0), halign = :right)

# CRC-32 (ISO 3309, as used by PNG) of the bytes in `data`
function png_crc32(data)
    crc = 0xffffffff
    for b in data
        crc ⊻= UInt32(b)
        for _ in 1:8
            crc = (crc & 0x00000001) != 0 ? (crc >> 1) ⊻ 0xedb88320 : crc >> 1
        end
    end
    return ~crc
end

# set the resolution stored in a PNG (pHYs chunk) to `dpi`, leaving the pixels
# untouched. Programs like Word use it to determine the physical image size
function set_png_dpi!(file, dpi)
    bytes = read(file)
    be32(x) = reinterpret(UInt8, [hton(UInt32(x))])
    ppm = round(UInt32, dpi / 0.0254) # pixels per metre
    data = vcat(Vector{UInt8}("pHYs"), be32(ppm), be32(ppm), UInt8[1]) # unit: metre
    chunk = vcat(be32(9), data, be32(png_crc32(data)))
    # walk the chunks: replace an existing pHYs chunk, otherwise insert after IHDR
    i = 9 # first chunk, after the 8 byte signature
    ihdr_end = nothing
    while i <= length(bytes) - 11
        len = Int(ntoh(reinterpret(UInt32, bytes[i:i+3])[1]))
        type = String(bytes[i+4:i+7])
        chunk_end = i + 12 + len - 1
        if type == "IHDR"
            ihdr_end = chunk_end
        elseif type == "pHYs"
            write(file, vcat(bytes[1:i-1], chunk, bytes[chunk_end+1:end]))
            return file
        elseif type == "IDAT"
            break # pHYs must precede the image data
        end
        i = chunk_end + 1
    end
    write(file, vcat(bytes[1:ihdr_end], chunk, bytes[ihdr_end+1:end]))
    return file
end

# save as vector PDF (fonts embedded by Cairo) plus a 600 dpi PNG preview
function pab_save(fig, fig_no, cols; dir = "figs/ms")
    w, h = fig.scene.viewport[].widths
    # Makie rounds the figure size to whole units (pt)
    @assert abs(w - pab_width[cols]) <= 1 "figure width must be $(cols) column(s)"
    @assert h <= pab_max_h + 1e-6 "figure height exceeds 24 cm"
    mkpath(dir)
    stem = joinpath(dir, "Fig$(fig_no)_$(cols)col")
    save("$(stem).pdf", fig; pt_per_unit = 1)
    # 1 unit = 1 pt, so 600/72 px per unit gives 600 dpi. CairoMakie stores the
    # resolution assuming 1 unit = 1/96 inch (800 dpi here), which makes e.g. Word
    # import the PNG at 3/4 of its size: overwrite it with the actual 600 dpi
    png_dpi = 600
    save("$(stem).png", fig; px_per_unit = png_dpi / 72)
    set_png_dpi!("$(stem).png", png_dpi)
    return stem
end
const Rate = typeof(1.0u"m/Myr")
const Amount = typeof(1.0u"m")
const Length = typeof(1.0u"m")
const Time = typeof(1.0u"Myr")

const time_axis_label = "Elapsed model time [Myr]"
const water_depth_label = "Water depth [m]"
const production_label = "Production [m/Myr]"
const distance_label = "Distance from shore [km]"
const depth_label = "Depth [m]"
# depth axes count downwards from sea level, which the label already implies:
# show tick values without the minus sign
positive_ticks(vs) = [isinteger(v) ? string(Int(abs(v))) : string(abs(v)) for v in vs]

TAG1 = "platform"
TAG2 = "ramp"

function explode_quad_vertices(v::Array{Float64,3})
    w, h, d = size(v)
    points = zeros(Float64, w, h - 1, 2, d)
    n_vertices = 2 * w * (h - 1)
    n_quads = (w - 1) * (h - 1)
    @views points[:, :, 1, :] = v[1:end, 1:end-1, :]
    @views points[:, :, 2, :] = v[1:end, 2:end, :]
    idx = reshape(1:n_vertices, w, (h - 1), 2)
    vtx1 = reshape(idx[1:end-1, :, 1], n_quads)
    vtx2 = reshape(idx[2:end, :, 1], n_quads)
    vtx3 = reshape(idx[2:end, :, 2], n_quads)
    vtx4 = reshape(idx[1:end-1, :, 2], n_quads)
    return reshape(points, n_vertices, d),
           vcat(hcat(vtx1, vtx2, vtx3), hcat(vtx1, vtx3, vtx4))
end

function profile_plot!(f::F, ax::Axis, header::Header, data::DataSlice; mesh_args...) where {F}
    color = f.(eachslice(data.deposition, dims=(2, 3)))
    profile_plot!(ax, header, data; color=color, mesh_args...)
end

function plot_unconformities(ax::Axis, header::Header, data::DataSlice, minwidth::Int; kwargs...)
    n_facies, n_x, n_t = size(data.production)
    total_subsidence = (header.axes.t[end] - header.axes.t[1]) * header.subsidence_rate
    initial_topography = header.initial_topography[data.slice...]
    sc = stratigraphic_column(data)
    h = repeat(initial_topography .- total_subsidence, 1, n_t+1)
    @views h[:, 2:end] .+= cumsum(sum(sc, dims=1)[1,:,:], dims=2)
    x = header.axes.x |> in_units_of(u"km")
    combined_acc = dropdims(sum(sc, dims = 1), dims = 1) |> in_units_of(u"m")
    wi = data.write_interval
    hiatus = skeleton(combined_acc .< 0.000001, minwidth=minwidth)

    if !isempty(hiatus[1])
        verts = [(x[pt[1]], h[pt...] |> in_units_of(u"m")) for pt in hiatus[1]]
        linesegments!(ax, vec(permutedims(verts[hiatus[2]])); kwargs...)
    end
end

function profile_plot!(ax::Axis, header::Header, data::DataSlice; color::AbstractArray, mesh_args...)
    x = header.axes.x |> in_units_of(u"km")
    t = header.axes.t |> in_units_of(u"Myr")

    n_facies, n_x, n_t = size(data.production)
    total_subsidence = (header.axes.t[end] - header.axes.t[1]) * header.subsidence_rate
    initial_topography = header.initial_topography[data.slice...]
    sc = stratigraphic_column(data)
    h = repeat(initial_topography .- total_subsidence, 1, n_t+1)
    @views h[:, 2:end] .+= cumsum(sum(sc, dims=1)[1,:,:], dims=2)

    verts = zeros(Float64, n_x, n_t+1, 2)
    @views verts[:, :, 1] .= x
    @views verts[:, :, 2] .= h |> in_units_of(u"m")
    v, f = explode_quad_vertices(verts)

    total_subsidence = header.subsidence_rate * (header.axes.t[end] - header.axes.t[1])
    bedrock = (header.initial_topography[data.slice...] .- total_subsidence) |> in_units_of(u"m")
    lower_limit = minimum(bedrock) - 20
    band!(ax, x, lower_limit, bedrock; color=:gray, label="initial topography")
    lines!(ax, x, bedrock; color=:black, label="initial topography")
    ylims!(ax, lower_limit + 10, nothing)
    xlims!(ax, x[1], x[end])
    ax.xlabel = "Distance from shore [km]"
    ax.ylabel = depth_label
    ax.ytickformat = positive_ticks

    c = reshape(color, n_x * n_t)
    mesh!(ax, v, f; color=vcat(c, c), rasterize=raster_ppu, mesh_args...)
end

function plot_sealevel!(ax::Axis, header::Header)
    sea_level = header.sea_level[end] |> in_units_of(u"m")
    hlines!(ax, sea_level, color=:lightblue, linewidth=lw_sealevel, label="final sea level")
end



function sediment_profile!(ax::Axis, header::Header, data::DataSlice;
                           show_unconformities::Union{Nothing,Bool,Int} = true,
                           show_coeval_lines::Union{Bool,Tuple{Int, Int},Vector{Int},Vector{Time}} = true,
                           show_sealevel::Bool = true,
                           title = "Sediment profile")
    x = header.axes.x |> in_units_of(u"km")
    t = header.axes.t |> in_units_of(u"Myr")

    n_facies, n_x, n_t = size(data.production)
    total_subsidence = (header.axes.t[end] - header.axes.t[1]) * header.subsidence_rate
    initial_topography = header.initial_topography[data.slice...]
    sc = stratigraphic_column(data)
    h = repeat(initial_topography .- total_subsidence, 1, n_t+1)
    @views h[:, 2:end] .+= cumsum(sum(sc, dims=1)[1,:,:], dims=2)

    if show_sealevel
        plot_sealevel!(ax, header)
    end

    plot = profile_plot!(argmax, ax, header, data; alpha=1.0,
        colormap=cgrad(Makie.wong_colors()[1:n_facies], n_facies, categorical=true))

    minwidth = 10
    if show_unconformities
        plot_unconformities(ax, header, data,minwidth; label = "unconformities",
                        color=:white, linestyle=:dash, linewidth=lw_unconf)
    end

    if show_coeval_lines
        coeval_lines!(ax, header, data, age_depth_model(header, data), collect(st_div); color=:black, linestyle=:dash, linewidth=lw_ref)
    end

    ax.title = title
    return plot
end

elevation(h::Header, d::DataSlice) =
    let bl = h.initial_topography[d.slice..., na],
        sr = h.axes.t[end] * h.subsidence_rate

        bl .+ d.sediment_thickness .- sr
    end

water_depth(header::Header, data::DataSlice) =
    let h = elevation(header, data),
        wi = data.write_interval,
        s = header.subsidence_rate .* (header.axes.t[1:wi:end] .- header.axes.t[end]),
        l = header.sea_level[1:wi:end]

        h .- (s.+l)[na, :]
    end


function dominant_facies!(ax::Axis, header::Header, data::DataSlice;
    show::Symbol = :both,
    smooth_size::NTuple{2,Int} = (3, 11),
    colors = Makie.wong_colors())

    if show ∉ [:model, :preserved, :both]
        error("expected argument `show` to be one of `:model`, `:preserved`, `:both`; got $(show)")
    end

    prec = 10^-8 # prec. in m - below acc. is considered 0

    n_facies = size(data.production)[1]
    colormax(d) = getindex.(argmax(d; dims=1)[1, :, :], 1)

    wi = data.write_interval
    blur = convolution(Shelf, ones(Float64, smooth_size...) ./ *(smooth_size...))
    wd = zeros(Float64, length(header.axes.x), length(header.axes.t[1:wi:end]))
    blur(water_depth(header, data) / u"m", wd)

    ax.ylabel = "Elapsed model time [Myr]"
    ax.xlabel = "Distance from shore [km]"
    ax.title = "Wheeler diagram"
    
    xkm = header.axes.x |> in_units_of(u"km")
    tmyr = header.axes.t[1:wi:end] |> in_units_of(u"Myr")


    ft = if show == :model
        dominant_facies = colormax(data.deposition)
        dominant_facies = Matrix{Union{Missing, Int}}(dominant_facies)
        dominant_facies[ wd .> 0] .= missing
        heatmap!(ax, xkm, tmyr, dominant_facies;
            colormap=cgrad(colors[1:n_facies], n_facies, categorical=true),
            colorrange=(0.5, n_facies + 0.5),
            nan_color = :white, rasterize = raster_ppu)
    elseif show == :preserved
        sc = stratigraphic_column(data)
        dominant_facies = colormax(sc)
        dominant_facies = Matrix{Union{Missing, Int}}(dominant_facies)
        combined_acc = dropdims(sum(sc, dims = 1), dims = 1) |> in_units_of(u"m")
        dominant_facies[ combined_acc .< prec] .= missing
        heatmap!(ax, xkm, tmyr, dominant_facies;
            colormap=cgrad(colors[1:n_facies], n_facies, categorical=true),
            colorrange=(0.5, n_facies + 0.5),
            nan_color = :white, rasterize = raster_ppu)
    else
        sc = stratigraphic_column(data)
        dominant_facies_model = colormax(data.deposition)
        dominant_facies_model = Matrix{Union{Missing, Int}}(dominant_facies_model)
        dominant_facies_model[ wd .> 0] .= missing
        heatmap!(ax, xkm, tmyr, dominant_facies_model;
            colormap=cgrad(colors[1:n_facies], n_facies, categorical=true),
            colorrange=(0.5, n_facies + 0.5), alpha=0.3,
            nan_color = :white, rasterize = raster_ppu)
        dominant_facies_preserved = colormax(sc)
        dominant_facies_preserved = Matrix{Union{Missing, Int}}(dominant_facies_preserved)
        combined_acc = dropdims(sum(sc, dims = 1), dims = 1) |> in_units_of(u"m")
        dominant_facies_preserved[ combined_acc .< prec] .= missing
        heatmap!(ax, xkm, tmyr, dominant_facies_preserved;
            colormap=cgrad(colors[1:n_facies], n_facies, categorical=true),
            colorrange=(0.5, n_facies + 0.5),
            nan_color = :transparent, rasterize = raster_ppu)
    end

    #contourf!(ax, xkm, tmyr, wd;
    #    levels=[0.0, 10000.0], colormap=Reverse(:grays))
    #contour!(ax, xkm, tmyr, wd;
    #    levels=[0], color=:black, linewidth=2)
    return ft
end

function coeval_lines!(ax::Axis, header::Header, data::DataSlice, adm::AbstractMatrix{Amount}, tics::Vector{Int}; kwargs...)
    x = header.axes.x |> in_units_of(u"km")
    h = adm |> in_units_of(u"m")
    for t in tics
        lines!(ax, x, h[:, t]; kwargs...)
    end
end

function coeval_lines!(ax::Axis, header::Header, data::DataSlice, adm::AbstractMatrix{Amount}, tics::Vector{Time}; kwargs...)
    t = header.axes.t[1:data.write_interval:end]
    indices::Vector{Int} = [searchsortedfirst(t, i) for i in tics]
    coeval_lines!(ax, header, data, adm, indices; kwargs...)
end

function age_depth_model(header::Header, data::DataSlice)
    x = header.axes.x |> in_units_of(u"km")
    t = header.axes.t |> in_units_of(u"Myr")

    n_facies, n_x, n_t = size(data.production)
    total_subsidence = (header.axes.t[end] - header.axes.t[1]) * header.subsidence_rate
    initial_topography = header.initial_topography[data.slice...]
    sc = stratigraphic_column(data)
    h = repeat(initial_topography .- total_subsidence, 1, n_t+1)
    @views h[:, 2:end] .+= cumsum(sum(sc, dims=1)[1,:,:], dims=2)
    return h
end

const tag_titles = Dict(TAG1 => "Platform", TAG2 => "Ramp")

# eustatic sea level (bottom axis, blue) and cumulative subsidence (top axis,
# vermillion, dashed) against model time; no title, the coloured axis labels
# identify the curves. Returns the sea level axis
function sealevel_subsidence!(cell, header; x_ext = 0, ylabel = time_axis_label,
                              sub_ticks = WilkinsonTicks(3))
    t_lim = (header.axes.t[1] |> in_units_of(u"Myr"), header.axes.t[end] |> in_units_of(u"Myr"))
    sl_col = Makie.wong_colors()[1]
    sub_col = Makie.wong_colors()[6]
    sl = header.sea_level |> in_units_of(u"m")
    sl_lim = (minimum(sl), maximum(sl) + x_ext)
    if sl_lim[1] == sl_lim[2]   # constant sea level
        sl_lim = (sl_lim[1] - 1, sl_lim[2] + 1)
    end
    x_ext = min(x_ext, sl_lim[2] - sl_lim[1])
    # ticks and tick labels in the colour of the curve, like the axis labels
    ax = Axis(cell, xlabel = "Eustatic sea level [m]", xlabelcolor = sl_col,
              xticklabelcolor = sl_col, xtickcolor = sl_col,
              bottomspinecolor = sl_col, topspinevisible = false,
              ylabel = ylabel, limits = (sl_lim, t_lim))
    lines!(ax, sl, header.axes.t |> in_units_of(u"Myr"), color = sl_col)
    subsidence = (header.axes.t .- header.axes.t[1]) .* header.subsidence_rate |> in_units_of(u"m")
    # subsidence spans the same part of the panel as the sea level curve, so it
    # stays clear of annotations placed in the extension x_ext
    sub_max = maximum(subsidence) * (sl_lim[2] - sl_lim[1]) / (sl_lim[2] - x_ext - sl_lim[1])
    ax_sub = Axis(cell, xaxisposition = :top, xlabel = "Subsidence [m]",
                  xlabelcolor = sub_col, xticklabelcolor = sub_col, xtickcolor = sub_col,
                  limits = ((0, sub_max), t_lim),
                  xticks = sub_ticks, topspinevisible = true, topspinecolor = sub_col)
    hidespines!(ax_sub, :l, :r, :b)
    hideydecorations!(ax_sub)
    lines!(ax_sub, subsidence, header.axes.t |> in_units_of(u"Myr"),
           color = sub_col, linestyle = :dash)
    linkyaxes!(ax, ax_sub)
    return ax
end

# Systems tract labels in a sediment profile, placed on the proximal part only
# (x <= prox_max). Tracts are labelled in order of decreasing proximal
# thickness. A label (8 pt, reduced to 7 or 6 pt if needed) must lie inside its
# tract, i.e. between the bounding coeval lines over its full width, and must
# not cross a sampling location line, another label, the end sea level or the
# axis edge. Among valid positions, the one with the largest vertical clearance
# is used. Each label sits on a translucent white box for legibility on the
# facies colours. Tracts without a valid position are skipped.
# The figure layout must be final (limits are needed to convert pt to data units).
function st_profile_labels!(fig, ax, header, data, adm; coeval = collect(st_div),
                            labels = st_labels, prox_max = 12.0, loc = sampl_loc,
                            margin = 1.5, box_alpha = 0.6)
    Makie.update_state_before_display!(fig)
    x = header.axes.x |> in_units_of(u"km")
    h = adm |> in_units_of(u"m")
    t = header.axes.t[1:data.write_interval:end]
    lims = ax.finallimits[]
    vp = ax.scene.viewport[]
    km_per_pt = lims.widths[1] / vp.widths[1]
    m_per_pt = lims.widths[2] / vp.widths[2]
    sea_level = header.sea_level[end] |> in_units_of(u"m")
    loc_km = loc |> in_units_of(u"km")
    font = Makie.to_font("Arial")

    bounds = [header.axes.t[1], coeval..., header.axes.t[end]]
    idx = [searchsortedfirst(t, b) for b in bounds]
    idx[end] = length(t)
    prox = findall(<=(prox_max), x)
    thick = [maximum(h[prox, idx[j + 1]] .- h[prox, idx[j]]) for j in eachindex(labels)]

    placed = NTuple{4,Float64}[]
    skipped = String[]
    for j in sortperm(thick, rev = true)
        lo, hi = idx[j], idx[j + 1]
        best = nothing
        for fs in (8, 7, 6)
            bb = Makie.text_bb(labels[j], font, fs)
            w = (bb.widths[1] + 2margin) * km_per_pt
            hgt = (bb.widths[2] + 2margin) * m_per_pt
            for i in prox
                xl, xr = x[i] - w / 2, x[i] + w / 2
                (xl < lims.origin[1] || xr > prox_max) && continue
                cols = findall(xx -> xl <= xx <= xr, x)
                bottom = maximum(h[cols, lo]); top = minimum(h[cols, hi])
                clearance = (top - bottom) - hgt
                clearance <= 0 && continue
                y = (top + bottom) / 2
                yb, yt = y - hgt / 2, y + hgt / 2
                yt > sea_level && continue
                any(l -> xl <= l <= xr, loc_km) && continue
                any(b -> !(xr < b[1] || xl > b[2] || yt < b[3] || yb > b[4]), placed) && continue
                if best === nothing || clearance > best.clearance
                    best = (fs = fs, x = x[i], y = y, box = (xl, xr, yb, yt), clearance = clearance)
                end
            end
            best === nothing || break
        end
        if best === nothing
            push!(skipped, labels[j])
            continue
        end
        push!(placed, best.box)
        xl, xr, yb, yt = best.box
        poly!(ax, Rect2f(xl, yb, xr - xl, yt - yb); color = (:white, box_alpha), strokewidth = 0)
        text!(ax, best.x, best.y; text = labels[j], fontsize = best.fs, align = (:center, :center))
    end
    return skipped
end

# shared line styles in all figures: systems tract boundaries (and coeval
# lines) solid, sampling locations dashed
# horizontal lines at `times` from xs[1] to xs[2] (Wheeler diagram, sea level)
function time_lines!(ax, xs, times)
    for t in times
        lines!(ax, [xs...], fill(t, 2) |> in_units_of(u"Myr");
               color = :black, linewidth = lw_ref, linestyle = :solid)
    end
end
# vertical lines at the sampling locations from ys[1] to ys[2]
function sampling_lines!(ax, ys)
    for loc in sampl_loc
        lines!(ax, fill(loc, 2) |> in_units_of(u"km"), [ys...];
               color = pos_color, linewidth = pos_linewidth, linestyle = pos_linestyle)
    end
end
# systems tract labels right aligned at x (time axis vertical)
function st_labels_right!(ax, x)
    for (i, lab) in enumerate(st_labels)
        text!(ax, x, st_pos[i] |> in_units_of(u"Myr"); text = lab,
              align = (:right, :center), offset = (-2, 0))
    end
end

const factory_names = ["Euphotic", "Oligophotic", "Aphotic"]

# 2 x 2 layout: A profile  | legend
#               B Wheeler  | C sea level and subsidence
# filename: CarboKitten output; title: prefix of the panel titles
# coeval: times of the coeval lines; st_names: label systems tracts in C?
# show_loc: show sampling locations?
# with st_names, systems tracts are also labelled proximally in A and in B
function plot_supp_fig(filename, fig_no, title; coeval = collect(st_div),
                       st_names = true, show_loc = false)
    # extra right padding for the last tick labels of panel C
    fig = Figure(size=(18cm, 16cm), figure_padding = (4, 10, 4, 4))

    header, data = read_slice(filename, :profile)
    adm = age_depth_model(header, data)
    n_facies = size(data.production)[1]
    t_myr = header.axes.t |> in_units_of(u"Myr")

    ax_sed = Axis(fig[1,1])
    ax_wheel = Axis(fig[2,1])
    linkxaxes!(ax_sed, ax_wheel)
    sediment_profile!(ax_sed, header, data, show_coeval_lines=false, show_unconformities = true,
                      title = "$(title): Sediment profile")
    coeval_lines!(ax_sed, header, data, adm, coeval; color=:black, linestyle=:solid, linewidth=lw_ref)

    dominant_facies!(ax_wheel, header, data, show=:both)
    ax_wheel.title = "$(title): Wheeler diagram"
    pos_min = header.axes.x |> in_units_of(u"km") |> minimum
    pos_max = header.axes.x |> in_units_of(u"km") |> maximum
    time_lines!(ax_wheel, (pos_min, pos_max), coeval)
    if show_loc
        sampling_lines!(ax_sed, ((minimum(adm) |> in_units_of(u"m")) - 20, 0))
        sampling_lines!(ax_wheel, (t_myr[1], t_myr[end]))
    end

    # legend for the profile and the carbonate factories (also Wheeler diagram)
    # in the otherwise empty upper right cell
    facies_cols = Makie.wong_colors()[1:n_facies]
    prof_elems = Any[LineElement(color = :lightblue, linewidth = lw_sealevel),
                     [PolyElement(color = :gray), LineElement(color = :black, linewidth = lw_main)]]
    prof_labels = ["Final sea level", "Initial topography"]
    if show_loc
        push!(prof_elems, LineElement(color = pos_color, linewidth = pos_linewidth,
                                      linestyle = pos_linestyle))
        push!(prof_labels, "Sampling location")
    end
    Legend(fig[1,2],
           [prof_elems, [PolyElement(color = c) for c in facies_cols]],
           [prof_labels, factory_names[1:n_facies]],
           ["Sediment profile", "Dominant carbonate factory"],
           tellheight = false, tellwidth = false, titlefont = :regular,
           gridshalign = :left, titlehalign = :left, valign = :top,
           patchsize = (16, 10), rowgap = 2)

    # room for the systems tract labels right of the sea level curve
    fig_ext = st_names ? 14 : 0
    ax_sl = sealevel_subsidence!(fig[2, 2], header; x_ext = fig_ext, ylabel = "")
    sl_lim = ax_sl.limits[][1]
    time_lines!(ax_sl, sl_lim, coeval)
    if st_names
        # systems tract labels at the distal (right) end of the Wheeler diagram
        st_labels_right!(ax_wheel, pos_max)
        st_labels_right!(ax_sl, sl_lim[2])
    end

    linkyaxes!(ax_wheel, ax_sl)
    colsize!(fig.layout, 2, Relative(0.3))
    panel_label!(fig, 1, 1, "A")
    panel_label!(fig, 2, 1, "B")
    panel_label!(fig, 2, 2, "C")
    if st_names
        # after all other content, so the layout is final
        skipped = st_profile_labels!(fig, ax_sed, header, data, adm; coeval = coeval,
                                     loc = show_loc ? sampl_loc : typeof(sampl_loc)())
        isempty(skipped) || println("Fig. $(fig_no), panel A: no space for systems tract label(s) ",
                                    join(skipped, ", "))
    end
    pab_save(fig, fig_no, 2; dir = "figs/sm")
end

# main runs: coeval lines at systems tract boundaries, sampling locations
plot_sfig3() = plot_supp_fig("data/$(TAG1).h5", "S3", "Platform"; show_loc = true)
plot_sfig4() = plot_supp_fig("data/$(TAG2).h5", "S4", "Ramp"; show_loc = true)
# pre-runs (1 Myr, constant sea level): coeval lines every 0.25 Myr
const coeval_prerun = collect(0.25u"Myr":0.25u"Myr":0.75u"Myr")
plot_sfig1() = plot_supp_fig("data/$(TAG1)_prerun.h5", "S1", "Platform pre-run";
                             coeval = coeval_prerun, st_names = false)
plot_sfig2() = plot_supp_fig("data/$(TAG2)_prerun.h5", "S2", "Ramp pre-run";
                             coeval = coeval_prerun, st_names = false)
# transitions: same sea level as the main runs
plot_sfig17() = plot_supp_fig("data/platform_to_ramp.h5", "S17", "Platform to ramp")
plot_sfig18() = plot_supp_fig("data/ramp_to_platform.h5", "S18", "Ramp to platform")


plot_fig1 = function()
    fig = Figure(size=(18cm, 19.5cm))

    # profiles (A, D) and Wheeler diagrams (E, G): systems tract boundaries
    # (solid), sampling locations (dashed), systems tract labels
    cells = Dict(TAG1 => (prof = fig[1:2, 1:2], wheel = fig[3, 1:2]),
                 TAG2 => (prof = fig[1:2, 4:5], wheel = fig[3, 4:5]))
    prof_axes = Dict()
    ft = nothing
    for tag in (TAG1, TAG2)
        header, data = read_slice("data/$(tag).h5", :profile)
        adm = age_depth_model(header, data)
        ax = Axis(cells[tag].prof)
        sediment_profile!(ax, header, data, show_unconformities = true, show_coeval_lines = false,
                          title = "$(tag_titles[tag]): Sediment profile")
        coeval_lines!(ax, header, data, adm, collect(st_div), linewidth = lw_ref, color = :black, linestyle = :solid)
        sampling_lines!(ax, ((minimum(adm) |> in_units_of(u"m")) - 20, 0))
        ax.xlabel = distance_label
        ax.ylabel = depth_label
        prof_axes[tag] = (ax, header, data, adm)

        ax = Axis(cells[tag].wheel)
        f = dominant_facies!(ax, header, data)
        ax.title = "$(tag_titles[tag]): Wheeler diagram"
        tag == TAG1 && (ft = f)
        x_km = header.axes.x |> in_units_of(u"km")
        t_myr = header.axes.t |> in_units_of(u"Myr")
        time_lines!(ax, (x_km[1], x_km[end]), collect(st_div))
        sampling_lines!(ax, (t_myr[1], t_myr[end]))
        st_labels_right!(ax, x_km[end])
    end
    panel_label!(fig, 1:2, 1:2, "A")
    panel_label!(fig, 1:2, 4:5, "D")
    panel_label!(fig, 3, 1:2, "E")
    panel_label!(fig, 3, 4:5, "G")
    header, data = read_slice("data/$(TAG2).h5", :profile)

    ax_prod1 = Axis(fig[1, 3])
    max_depth = minimum(header.initial_topography)
    h5open("data/$(TAG1).h5", "r") do fid
        production_curve!(ax_prod1, fid["input"], max_depth=max_depth)
    end
    ax_prod1.ylabel = water_depth_label
    ax_prod1.ytickformat = positive_ticks
    ax_prod1.xlabel = production_label
    ax_prod1.title = "Platform"
    ax_prod1.xticks = 0:200:600
    panel_label!(fig, 1, 3, "B")

    ax_prod2 = Axis(fig[2, 3])
    max_depth = minimum(header.initial_topography)
    h5open("data/$(TAG2).h5", "r") do fid
        production_curve!(ax_prod2, fid["input"], max_depth=max_depth)
    end
    ax_prod2.ylabel = water_depth_label
    ax_prod2.ytickformat = positive_ticks
    ax_prod2.xlabel = production_label
    ax_prod2.title = "Ramp"
    ax_prod2.xticks = 0:200:600
    linkxaxes!(ax_prod1, ax_prod2)
    panel_label!(fig, 2, 3, "C")

    # bottom row: profile legend (A, D) and carbonate factory colour code
    # (also used in B, C, E, G), as in the supplementary figures
    bottom = fig[4, 1:5] = GridLayout(tellwidth = false)
    Legend(bottom[1, 1],
           [LineElement(color = :lightblue, linewidth = lw_sealevel),
            [PolyElement(color = :gray), LineElement(color = :black, linewidth = lw_main)],
            LineElement(color = pos_color, linewidth = pos_linewidth, linestyle = pos_linestyle)],
           ["Final sea level", "Initial topography", "Sampling location"];
           framevisible = false, patchsize = (16, 10), rowgap = 2, valign = :bottom)
    Colorbar(bottom[1, 2], ft, vertical = false, width = 200,
             ticks = (1:3, ["Euphotic", "Oligophotic", "Aphotic"]),
             label = "Dominant carbonate factory")
    colgap!(bottom, 30)

    ax_sl = sealevel_subsidence!(fig[3, 3], header; sub_ticks = 0:40:80)
    time_lines!(ax_sl, ax_sl.limits[][1], collect(st_div))
    panel_label!(fig, 3, 3, "F")

    # Wheeler diagrams tall enough for the systems tract labels (TST1, TST3: 0.25 Myr)
    rowsize!(fig.layout, 3, Fixed(170))

    # proximal systems tract labels in the profiles, once the layout is final
    for (tag, p) in (TAG1 => "A", TAG2 => "D")
        ax, header, data, adm = prof_axes[tag]
        skipped = st_profile_labels!(fig, ax, header, data, adm)
        isempty(skipped) || println("Fig. 1, panel $(p): no space for systems tract label(s) ",
                                    join(skipped, ", "))
    end
    pab_save(fig, 1, 2)
end


end

Plot.with_theme(Plot.pab_theme) do
    Plot.plot_fig1()

    Plot.plot_sfig1()
    Plot.plot_sfig2()
    Plot.plot_sfig3()
    Plot.plot_sfig4()
    Plot.plot_sfig17()
    Plot.plot_sfig18()
end
