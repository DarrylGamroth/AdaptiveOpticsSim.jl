"""Base type for physical optical elements and optical-domain models."""
abstract type AbstractOpticalElement end

"""Telescopes own revisioned pupil geometry used to prepare optical paths."""
abstract type AbstractTelescope <: AbstractOpticalElement end

"""Sources provide wavelength, direction, and declared radiometry."""
abstract type AbstractSource <: AbstractOpticalElement end

"""Controllable optics form surfaces that are applied to explicit pupil paths."""
abstract type AbstractControllableOptic <: AbstractOpticalElement end

"""Deformable mirrors implement prepared influence functions and surface formation."""
abstract type AbstractDeformableMirror <: AbstractControllableOptic end

"""Application policy for an already formed sampled optical surface."""
abstract type AbstractDMApplyMode end

"""Add a sampled surface OPD to the current path OPD."""
struct DMAdditive <: AbstractDMApplyMode end

"""Replace the current path OPD with a sampled surface OPD."""
struct DMReplace <: AbstractDMApplyMode end
