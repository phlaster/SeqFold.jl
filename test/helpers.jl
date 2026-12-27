# Shared test helpers used by the numerical test suites.

function _randna(n)
    String(rand("AGTC", n))
end

function _randconds()
    MeltingConditions(
        100*rand(), 100*rand(), 100*rand(), 5*rand(), 5*rand(),5*rand(), 5*rand()
    )
end

function _gc(seq::String)
    seq = uppercase(seq)
    if !all(in("AGTC"), seq)
        throw(ArgumentError("Invalid DNA sequence"))
    end
    count(in("GC"), seq) / length(seq)
end
