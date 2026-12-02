# Text edits of kryos par files by namelist group, shared by the par generators of tools/bin (include("parlib.jl")).
# A group is the block from its `&name` line to its `/` line; comments and every other line stay as they are.

"[(name, first line, last line)] of the &group ... / blocks of `lines`."
function groups(lines)
    out = Tuple{String,Int,Int}[]
    i = 1
    while i <= length(lines)
        m = match(r"^&(\w+)", lines[i])
        if m !== nothing
            j = i
            while !startswith(strip(lines[j]), "/"); j += 1; end
            push!(out, (String(m.captures[1]), i, j)); i = j
        end
        i += 1
    end
    out
end

grp(L, name) = (g = filter(x -> x[1] == name, groups(L)); isempty(g) ? error("no group &$name") : first(g))
hasgrp(L, name) = any(x -> x[1] == name, groups(L))
group_lines(L, name) = (g = grp(L, name); L[g[2]:g[3]])

"Replace group `name` by `body` (lines with &name ... /)."
replace_group(L, name, body) = (g = grp(L, name); vcat(L[1:g[2]-1], body, L[g[3]+1:end]))

"Insert `body` after group `name`, separated by an empty line."
insert_after(L, name, body) = (g = grp(L, name); vcat(L[1:g[3]], [""], body, L[g[3]+1:end]))

"Replace group `name` by `body`, or insert it after group `after` if absent."
setgroup(L, name, after, body) = hasgrp(L, name) ? replace_group(L, name, body) : insert_after(L, after, body)

"Delete group `name` and the empty lines after it."
function delete_group(L, name)
    g = grp(L, name)
    hi = g[3] + 1
    while hi <= length(L) && isempty(strip(L[hi])); hi += 1; end
    vcat(L[1:g[2]-1], L[hi:end])
end

"""
Set `key = val` in group `name`, keeping the line's comment, or setting one (`note`), or appending to it (`add`).
With `insert = true` a missing key is added before the group's `/` (comment `note`).
"""
function setkey(L, name, key, val; note = "", add = "", insert = false)
    g = grp(L, name); L = copy(L)
    for i in g[2]:g[3]
        m = match(Regex("^(\\s*" * key * "\\s*=\\s*)([^!]*?)(\\s*!.*)?\$"), L[i])
        if m !== nothing
            c = isempty(note) ? (m[3] === nothing ? "" : "   " * strip(m[3])) : "   ! " * note
            isempty(add) || (c = (m[3] === nothing ? "   !" : "   " * strip(m[3])) * " " * add)
            L[i] = m[1] * val * c
            return L
        end
    end
    insert || error("no key $key in &$name")
    line = rpad("    " * key, 18) * "= " * val * (isempty(note) ? "" : "   ! " * note)
    vcat(L[1:g[3]-1], [line], L[g[3]:end])
end

"Delete key `key` of group `name` (every line of it)."
function delkey(L, name, key)
    g = grp(L, name)
    keep = [!(g[2] <= i <= g[3] && occursin(Regex("^\\s*" * key * "\\s*="), L[i])) for i in eachindex(L)]
    L[keep]
end

"""
Copy of group `name` renamed to `newname`, with each pair of `subs` (pattern => replacement) applied to the copy's
lines (values and comments).
"""
function clone_group(L, name, newname, subs...)
    body = copy(group_lines(L, name))
    body[1] = replace(body[1], "&" * name => "&" * newname; count = 1)
    for p in subs
        body[2:end] = replace.(body[2:end], p)
    end
    body
end
