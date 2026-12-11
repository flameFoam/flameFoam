# Changelog

## [0.12.5] - 2026-12-11
### Added
- Error messages for incompatible combustion, turbulence models and correlations
### Changed
- No longer need to specify Lewis number (Le) and unburnt mixture thermal
  diffusivity when they are not used
- Removed unnecessary field writing
- Critical velocity gradient (gcr) must now be specified when quenching is on
- Minor changes, fixes and clean-ups

## [0.12.4] - 2026-09-14
### Added
- Correction for unburnt mixture density rhoU
### Changed
- Fixed hydrogen heating value to 1.1996e+8

## [0.12.3] - 2026-05-29
### Added
- Quenching and wall quenching models for RANS
- Unburnt mixture temperature estimation
- Lewis number dependence for Zimont correlation
- Support for resuming previously interrupted simulations
- Tutorial case
### Changed
- Fixed ETFC mass diffusivity term
- Minor changes, fixes and clean-ups

## [0.12.2] - 2022-06-14
### Added
- Artificial neuron network based model of laminar burning velocity
- LES combustion models
- ETFC combustion model
### Changed
- Ported to OF9
- Refactored combustion modeling
- Minor changes, fixes and clean-ups

## [0.8] - 2021-01-14
### Changed
- Initial public release