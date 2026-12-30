# Exact revisions of the packages measured; shared by benchmark/ and experiments/.

import Pkg
using InteractiveUtils: versioninfo

# What was installed for `mod`, one line. A package tracked by path is a git checkout: its
# commit, and any uncommitted changes (the results directories aside, which runs write to).
# Any other package is identified by the tree hash in the manifest, never by git: its
# install directory could lie inside an unrelated repository.
function revision(mod::Module)
    info = get(Pkg.dependencies(), Base.PkgId(mod).uuid, nothing)
    info === nothing && error("$mod is not in the active environment: run with --project=benchmark or --project=experiments")
    if info.is_tracking_path
        dir = info.source
        head = try
            readchomp(`git -C $dir rev-parse HEAD`)
        catch
            error("cannot record the revision of $mod: $dir is not a readable git checkout")
        end
        changes = readlines(`git -C $dir status --porcelain -- . :\(exclude\)benchmark/results :\(exclude\)experiments/exchange/results :\(exclude\)experiments/contagion/results :\(exclude\)experiments/mechanism/results :\(exclude\)experiments/assignment/results :\(exclude\)experiments/averaged/results`)
        isempty(changes) && return "$(info.version), commit $head, clean"
        @warn "$mod has uncommitted changes: commit $head does not identify the code measured" changes
        return "$(info.version), commit $head, DIRTY ($(length(changes)) changed or untracked paths)"
    end
    from = info.is_tracking_repo ? "$(info.git_source)#$(info.git_revision)" : "registered"
    return "$(info.version), $from, git-tree-sha1 $(info.tree_hash)"
end

# The machine, Julia and the revisions, as text.
function print_provenance(io::IO, revisions)
    println(io, "CPU: ", Sys.cpu_info()[1].model, " (", Sys.CPU_THREADS, " logical cores)")
    println(io, "Julia threads: ", Threads.nthreads())
    println(io)
    versioninfo(io)
    println(io)
    for (name, rev) in revisions
        println(io, name, ": ", rev)
    end
end
