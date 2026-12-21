# MocosSimLauncher

A CLI launcher for MocosSim simulation

[![Build Status](https://app.travis-ci.com/MOCOS-COVID19/MocosSimLauncher.svg?branch=master)](https://app.travis-ci.com/MOCOS-COVID19/MocosSimLauncher)

## Hospitalization by age

The launcher passes `initial_conditions.hospitalization_multiplier_by_age`
to MocosSim. This example tests a 36% reduction for people under 60. Merge
the fields into the existing `initial_conditions` object, keeping the
immunization settings and other scenario data.

```json
{
  "initial_conditions": {
    "hospitalization_multiplier": 1.0,
    "death_multiplier": 1.0,
    "hospitalization_multiplier_by_age": {
      "00_14": 0.64,
      "15_34": 0.64,
      "35_59": 0.64,
      "60_79": 1.0,
      "80_plus": 1.0
    }
  }
}
```

TOML configurations use the table
`[initial_conditions.hospitalization_multiplier_by_age]` with the same keys.
Values multiply the global hospitalization multiplier. The default for every
omitted group is 1.0. The output still reports ages 0–4 and 5–14 separately.
Hospitalization risk affects severe and critical outcomes, so compare both
admissions and deaths. Start a fresh trajectory when changing these factors
to include the effect on earlier infections.
