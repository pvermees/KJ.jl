"""
    blocks(run::Vector{Sample}, nblocks::Integer; absolute_buffer=2.0, relative_buffer=0.1)

Split a run into contiguous blocks of `nblocks` samples and merge the samples
within each block. The number of blocks is computed by rounding
`length(run) / nblocks`; therefore, use a block size that divides the run
length to avoid dropping trailing samples or indexing past the end of the run.

# Arguments
- `run`: Vector of samples to divide into blocks
- `nblocks`: Number of blocks to divide the run into
- `absolute_buffer`: Absolute time buffer for automatic window selection (default: 2.0 seconds)
- `relative_buffer`: Relative time buffer for automatic window selection (default: 0.1)

# Returns
- Vector of merged samples, one per block
"""
function blocks(run::Vector{Sample},
                nblocks::Integer;
                absolute_buffer::AbstractFloat=2.0,
                relative_buffer::AbstractFloat=0.1)
    if !iszero(length(run)%nblocks)
        @warn "Run length is not divisible by nblocks"
    end
    ns = div(length(run),nblocks)
    out = Vector{Sample}(undef,ns)
    for i in eachindex(out)
        start = (i-1)*nblocks + 1
        stop = start + nblocks - 1
        out[i] = merge_samples(run[start:stop];
                               absolute_buffer=absolute_buffer,
                               relative_buffer=relative_buffer)
    end
    return out
end
export blocks

function merge_samples(run::Vector{Sample};
                       absolute_buffer::AbstractFloat=2.0,
                       relative_buffer::AbstractFloat=0.1)
    nblocks = length(run)
    if nblocks < 2
        return run[1]
    end
    sname = ""
    datetime = run[1].datetime
    dat = copy(run[1].dat)
    t0 = 0.0
    bwin = nothing
    swin = nothing
    group = run[1].group
    maxsig = -Inf
    prev_length = size(dat,1)
    next_length = 0
    for i in 2:nblocks
        next_dat = copy(run[i].dat)
        next_dat[:,1] .+= dat[end,1] + next_dat[2,1] - next_dat[1,1]
        next_length = size(next_dat,1)
        append!(dat,next_dat)
        signals = getSignals(run[i])
        total_sig = dataframe_sum(signals)
        if total_sig > maxsig
            sname = run[i].sname
            maxsig = total_sig
            t0 = next_dat[1,1]
            end_of_signal = size(dat,1)
            start_of_signal = end_of_signal - next_length + 1
            start_of_blank = start_of_signal - prev_length + 1
            bwin = crop_windows(dat[:,1],
                                dat[start_of_blank,1],
                                dat[start_of_signal,1];
                                absolute_buffer=absolute_buffer,
                                relative_buffer=relative_buffer)
            swin = crop_windows(dat[:,1],
                                dat[start_of_signal,1],
                                dat[end_of_signal,1];
                                absolute_buffer=absolute_buffer,
                                relative_buffer=relative_buffer)
        end
        prev_length = next_length
    end
    return Sample(sname,datetime,dat,t0,bwin,swin,group)
end

function crop_windows(t::AbstractVector,
                      tstart::Number,
                      tstop::Number;
                      absolute_buffer::AbstractFloat=2.0,
                      relative_buffer::AbstractFloat=0.1)
    duration = tstop - tstart
    if duration > 2*absolute_buffer
        window_start = tstart + absolute_buffer
        window_stop = tstop - absolute_buffer
    else
        window_start = tstart + duration*relative_buffer
        window_stop = tstop - duration*relative_buffer
    end
    istart = findfirst(t .> window_start)
    istop = findfirst(t .> window_stop)
    [(istart,istop)]
end
