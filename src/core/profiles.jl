abstract type AbstractFidelityProfile end

struct ScientificProfile <: AbstractFidelityProfile end
struct FastProfile <: AbstractFidelityProfile end

default_fidelity_profile() = ScientificProfile()
