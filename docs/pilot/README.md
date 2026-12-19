# Pilot results: 25 bird species, Limpopo and Mpumalanga (run of 19 December 2026)

**All 25 species were modelled.** Spatially blocked cross-validation AUC ranges from 0.72 to 0.97. Twenty of the 25 species score 0.78 or higher.

The predictions cover 4,988 H3 resolution-6 cells × 12 months. The output keeps 868,994 species-cell-month rows with probability of at least 0.01.

## Data

- 82,944 SABAP2 full-protocol cards (2 hours or more), 2008–2025, from Limpopo and Mpumalanga.
- Covariates per pentad and per H3 cell:
  - CHELSA 1981–2010 monthly temperature and precipitation, plus bio1, bio4, bio12 and bio15.
  - Copernicus GLO-90 elevation and ruggedness.
  - ESA WorldCover 2021 land-cover fractions.
  - Distance to water.

## Model skill

Full table: [`sdm_metrics.csv`](sdm_metrics.csv). AUC comes from 5-fold cross-validation with 1° spatial blocks.

| Species | Detections | AUC |
| --- | ---: | ---: |
| Black-fronted Bushshrike | 327 | 0.97 |
| Chorister Robin-Chat | 2,393 | 0.96 |
| Malachite Sunbird | 2,156 | 0.95 |
| Blue Crane | 1,811 | 0.95 |
| Narina Trogon | 1,759 | 0.95 |
| Woodland Kingfisher | 18,902 | 0.94 |
| Gurney's Sugarbird | 968 | 0.92 |
| Red-backed Shrike | 16,961 | 0.92 |
| Purple-crested Turaco | 15,591 | 0.92 |
| Amur Falcon | 6,378 | 0.91 |
| Diederik Cuckoo | 21,539 | 0.89 |
| European Bee-eater | 23,318 | 0.88 |
| Barn Swallow | 31,763 | 0.86 |
| Yellow-billed Kite | 8,109 | 0.86 |
| Wahlberg's Eagle | 11,404 | 0.85 |
| Grey Go-away-bird | 40,342 | 0.85 |
| Lilac-breasted Roller | 28,243 | 0.84 |
| Southern Boubou | 26,292 | 0.80 |
| Arrow-marked Babbler | 36,890 | 0.79 |
| Grey-headed Bushshrike | 20,007 | 0.78 |
| Orange-breasted Bushshrike | 27,544 | 0.78 |
| African Fish Eagle | 26,460 | 0.78 |
| White-browed Scrub Robin | 36,230 | 0.74 |
| Crested Barbet | 37,082 | 0.72 |
| Bat Hawk | 288 | 0.72 |

Widespread generalists (Crested Barbet, White-browed Scrub Robin) score lower because they occur almost everywhere. That is expected: there is little to separate.

## Calibration

Before recalibration, raw out-of-fold calibration slopes were 0.37–0.95, meaning the boosted trees were over-confident. Each species' predictions are now passed through a logistic recalibration fitted on its out-of-fold predictions. After that, a value of 0.6 corresponds to roughly 6 records per 10 two-hour visits.

## Sanity checks

- **Woodland Kingfisher** is predicted from November to March in the Lowveld and bushveld and near zero from May to September. This matches its intra-African migration ([map](woodland_kingfisher.png)).
- **Red-backed Shrike** is a summer-only Palearctic migrant ([map](red_backed_shrike.png)).
- **Purple-crested Turaco** is a year-round resident tied to riverine and eastern forest ([map](purple_crested_turaco.png)).
- **Black-fronted Bushshrike** peaks at 0.29 per 2-hour visit around 23.8° S, 30.0° E, the Magoebaskloof and Woodbush forest area. It is low everywhere else, which fits a scarce forest specialist.

## Limits

- **Rare species** (Bat Hawk, peak probability 0.05; Gurney's Sugarbird) carry little information per card. Their Brier scores barely beat a constant-rate model, so these should be tier 2 or 3 in the app.
- **No NDVI yet.** No expert-range clipping and no sensitive-species masking either.
- **Single region.** The pilot covers two provinces. Extending to all of South Africa, Lesotho and Eswatini means changing `region.names` in `config/config.yml`.
