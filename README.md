# retens demo

![The satellite navigation demo running in the retens viewer](sat-kf/banner.jpg)

Demos of [retens](https://github.com/BearToCode/retens), a simulation library written in Rust.

## sat-kf: satellite navigation

A satellite in low Earth orbit estimates its position from Galileo pseudoranges with an extended Kalman filter.

- **Plant:** the orbit under a degree-12 gravity field, the drift of the receiver clock, and noisy pseudoranges to the satellites in view.
- **Flight computer:** a 1 Hz filter of position, velocity, clock bias and clock drift, which predicts with a degree-4 gravity field.

The viewer shows the nominal run and three Monte Carlo runs over 12 000 s.

### Run it

Clone `retens` next to this repository:

```
parent/
├── retens/
└── retens-demo/
```

Then, with a Rust toolchain that supports the 2024 edition:

```sh
cd sat-kf
cargo run --release
```

### Layout

| Path | Contents |
|---|---|
| `sat-kf/src/plant/` | the simulated satellite, clock and sensor |
| `sat-kf/src/fc/` | the flight computer and its filter |
| `sat-kf/src/dispersions.rs` | all the uncertainties, true and assumed |
| `sat-kf/src/gnss.rs` | the orbits of the Galileo satellites |
