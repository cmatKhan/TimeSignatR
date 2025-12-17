# TimeSignatR

Predict time-of-day from gene expression data using the TimeSignature algorithm.

## Overview

TimeSignatR implements the TimeSignature method for predicting circadian time from gene expression data. The algorithm uses elastic net regression on circular time coordinates (sine/cosine encoding) to naturally handle the cyclical nature of 24-hour time.

**Key features:**
- **Accurate**: Predicts time to within 2 hours in human subjects
- **Circular encoding**: Prevents artifacts at midnight boundary (23:00 and 01:00 are close)
- **Generalizable**: Works across studies, platforms, and conditions
- **Efficient**: Selects ~40 gene markers automatically via elastic net
- **Flexible**: Requires only 2 blood draws spaced 8-12 hours apart
- **Modern S4 interface** with legacy function compatibility

## Installation

```r
# From GitHub (development version)
# install.packages("devtools")
devtools::install_github("braunr/TimeSignatR")
```

## Quick Start

```r
library(TimeSignatR)

# Prepare your data
# expression: genes × samples matrix
# subject_ids: subject identifier for each sample
# times: sample collection times (24-hour format or "HH:MM")

# Train model
model <- train_timesignature(
  expression = my_expression_data,
  subject_ids = my_subject_ids,
  times = my_times,
  train_fraction = 0.5,    # 50% train, 50% test
  alpha = 0.5              # Elastic net mixing (0=ridge, 1=lasso)
)

# View model summary
show(model)

# Make predictions on new data
predicted_times <- predict(model, newdata = new_expression_data)

# Evaluate predictions
results <- evaluate_predictions(
  true_times = actual_times,
  pred_times = predicted_times
)
print(results)
```

## Algorithm Overview

TimeSignature solves the circular time prediction problem using three key insights:

1. **Circular encoding**: Time is converted to (X, Y) coordinates on a unit circle
   - `X = sin(2π × time/24)`, `Y = cos(2π × time/24)`
   - This ensures 23:00 and 01:00 are close, not 22 hours apart

2. **Multi-response regression**: Elastic net predicts both X and Y simultaneously
   - Uses `glmnet` with `family = "mgaussian"`
   - Inverse transformation: `time = atan2(X, Y) × 24/(2π)`

3. **Subject-level splitting**: Train/test split at subject level, not sample level
   - Prevents data leakage from within-subject correlations
   - More realistic evaluation of generalization

## Legacy Compatibility

Original function names from TimeStampFns.R are preserved with deprecation warnings:

```r
# Legacy syntax (deprecated but functional)
result <- trainTimeStamp(expr, subjIDs, times, trainFrac = 0.5)
predictions <- predTimeStamp(result, newx = new_data)

# Modern equivalent
model <- train_timesignature(expr, subjIDs, times, train_fraction = 0.5)
predictions <- predict(model, newdata = new_data)
```

## Development Status

**Version 1.0.0** - Phase 1 Complete

- ✅ Core TimeSignature algorithm implemented
- ✅ S4 class structure with modern interface
- ✅ Full backward compatibility with legacy functions
- ✅ Comprehensive documentation with roxygen2
- ⏳ Test suite and reproducibility validation (Phase 2)
- ⏳ Bioconductor integration (Phase 3)
- ⏳ ggplot2 visualization functions (Phase 4)
- ⏳ Tidymodels recipe steps (Phase 5)

## Citation

If you use TimeSignatR in your research, please cite:

> Braun R, Kath WL, Iwanaszko M, et al. (2018). Universal method for robust
> detection of circadian state from gene expression. *Proceedings of the National
> Academy of Sciences* 115(12):E2765-E2774. doi:10.1073/pnas.1800314115

## License

MIT License - see LICENSE file for details

## Contributing

This package is under active development as part of a refactoring effort to create a modern Bioconductor-compliant package. Contributions, bug reports, and feature requests are welcome via [GitHub issues](https://github.com/braunr/TimeSignatR/issues).

## See Also

- [CLAUDE.md](CLAUDE.md) - Comprehensive refactoring guide and implementation details
