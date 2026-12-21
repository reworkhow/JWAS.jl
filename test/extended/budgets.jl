module ExtendedBudgets

const RAM = 6 * 1024^3
const SCRATCH = 256 * 1024^2
const FIT_OUTPUT = 64 * 1024^2
const SECONDS = 1800

# The worker creates and removes one fit directory at a time. A directory
# can disappear between readdir and stat while the monitor samples it.
function tree_bytes(path)
    try
        islink(path) && return 0
        isdir(path) || return filesize(path)
        return sum(tree_bytes, readdir(path; join=true); init=0)
    catch err
        err isa Base.IOError && err.code == Base.UV_ENOENT || rethrow()
        return 0
    end
end

function check_limits(seconds, rss, disk)
    seconds <= SECONDS || error("Extended test time limit exceeded ($seconds s > $SECONDS s)")
    rss <= RAM || error("Worker RAM limit exceeded ($rss bytes > $RAM bytes)")
    disk <= SCRATCH || error("Scratch limit exceeded ($disk bytes > $SCRATCH bytes)")
    return true
end

function run_worker(cmd, dest, name, start)
    log = joinpath(dest, "$name.log")
    rss = disk = 0
    t0 = time()
    status = "failed"
    try
        mktempdir() do scratch
            open(log, "w") do io
                child = run(pipeline(addenv(cmd, "TMPDIR" => scratch); stdout=io, stderr=io); wait=false)
                try
                    while process_running(child)
                        if Sys.isunix()
                            pid = getpid(child)
                            kb = tryparse(Int, strip(read(ignorestatus(`ps -o rss= -p $pid`), String)))
                            isnothing(kb) || (rss = max(rss, 1024 * kb))
                        end
                        disk = max(disk, tree_bytes(scratch))
                        check_limits(time() - start, rss, disk)
                        sleep(1)
                    end
                    success(child) || error("Extended case $name failed (exit $(child.exitcode)). See $log")
                finally
                    process_running(child) && kill(child, Base.SIGKILL)
                    wait(child)
                end
            end
        end
        check_limits(time() - start, rss, disk)
        status = "completed"
    finally
        open(joinpath(dest, "resources.csv"), "a") do io
            println(io, join((name, status, round(time()-t0; digits=2), rss, disk), ','))
        end
    end
end

end
