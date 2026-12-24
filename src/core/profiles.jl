"""Base type for a fidelity policy passed to algorithms that offer a choice of model."""
abstract type AbstractFidelityProfile end

"""Select the scientific reference policy where an algorithm supports fidelity profiles."""
struct ScientificProfile <: AbstractFidelityProfile end
"""Select the reduced-cost implementation where the algorithm offers one."""
struct FastProfile <: AbstractFidelityProfile end

"""Return `ScientificProfile()`, the default fidelity policy."""
default_fidelity_profile() = ScientificProfile()
