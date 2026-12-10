"""
    PanelAutoError(message = "An error occurred in PanelAuto"; code = nothing)

Exception type of PanelAuto errors (pypanelauto: `PanelAutoError`).

Represents failures of the automatic estimation routines (ARIMA, ETS) and of
the panel wrapper. `code` is an optional error code or identifier for
downstream handling.

# Examples
```julia
throw(PanelAutoError("not enough observations"; code = 2001))
```
"""
struct PanelAutoError <: Exception
    message::String
    code::Union{Nothing, Int, String}
end
PanelAutoError(message::AbstractString = "An error occurred in PanelAuto";
               code = nothing) = PanelAutoError(String(message), code)

function Base.showerror(io::IO, e::PanelAutoError)
    print(io, "PanelAutoError: ", e.message)
    e.code === nothing || print(io, " [Code: ", e.code, "]")
end

"""
    as_dict(e::PanelAutoError)

Return the error as a dictionary with the keys `"error"` and `"code"`.
"""
as_dict(e::PanelAutoError) = Dict{String, Any}("error" => e.message,
                                               "code"  => e.code)
