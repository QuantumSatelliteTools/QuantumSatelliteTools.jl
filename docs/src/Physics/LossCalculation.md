```@meta
CurrentModule = QuantumSatelliteTools
```

# LossCalculation

```@docs
QuantumSatelliteTools.LossCalculation
```

```julia
using QuantumSatelliteTools.FreespaceChannels: FreespaceChannel
using QuantumSatelliteTools.LossCalculation

channel = FreespaceChannel(500_000, deg2rad(30); wavelength_nm=1550)
loss_dB = total_loss_dB(channel)
transmission = 1 - total_loss_prob(channel)
```

`_dB` functions return decibel loss; `_prob` functions return loss fractions.
Total loss combines geometry, atmosphere, and pointing. Reflector and swapping
losses are separate. Conversion results are not clamped.

The atmospheric model uses a plane-parallel layer and supports wavelengths of
550, 690, 850, and 1550 nm. Zero distance, layer height, or elevation gives zero
atmospheric path. Horizontal and satellite-pair atmospheric crossings are not
modeled, and stored weather conditions do not change attenuation.

## API

```@autodocs
Modules = [QuantumSatelliteTools.LossCalculation]
Order = [:constant, :type, :function]
```
