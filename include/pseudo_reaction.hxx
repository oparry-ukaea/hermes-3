#pragma once

#ifndef PSEUDO_REACTION_H
#define PSEUDO_REACTION_H

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include <bout/bout_enum_class.hxx>

#include "hermes_utils.hxx"
#include "low_n_sources.hxx"
#include "reaction.hxx"

// An enum representing different potential strategies for low-n sources; only standard is implemented.
// (BOUT_ENUM_CLASS specialises Options::as(), so must be in the global scope)
BOUT_ENUM_CLASS(LowNSrcsStrategy, standard)

namespace hermes {

/// A struct to aggregate the information needed to define a pseudo-reaction
struct PseudoReactionSpec {
  std::string reaction_str;
  PseudoReactionType type;
  std::string target_species;
  BoutReal density_threshold{0.0};
  BoutReal timescale{0.0};
  std::string limiting_species;
  BoutReal limiting_species_threshold{0.0};
  std::string boost_species;
  BoutReal boost_species_threshold{0.0};
  bool external_src_mom_energy_enabled{true};
  std::string strategy;
  std::string electron_species_for_ext_src;
};

/**
 * @brief Class representing a pseudo-reaction used in `LowNSources`.
 *
 * @details Uses the `Reaction` class to create sources that restore target species towards a threshold density.
 * Rates depend on the target deficit, the limiting-species density, and any molecular boost
 *
 */
class PseudoReaction : public Reaction {
public:
  static constexpr auto component_name = "pseudo_reaction";

  PseudoReaction(Options& options, const PseudoReactionSpec& spec);

protected:
  ///
  RateData get_rate(GuardedOptions& state) override;

  ///
  void transform_additional(GuardedOptions& state,
                            const RateData& rate_calc_results) override;

private:
  /// Type of the pseudo-reaction
  PseudoReactionType type;
  /// Whether external ion sources add momentum and energy sources as well as density
  bool external_src_mom_energy_enabled;
  /// Evolved electron species; receives a charge-balancing external source, if required
  std::string electron_species_for_ext_src;
  /// Threshold density below which the source term is activated
  BoutReal density_threshold;
  /// Deficit-reduction timescale in normalised units, before gates and boosts
  BoutReal timescale;
  /// Species whose density is restored by the reaction
  std::string target_species;
  /// Donor species for a conversion or corresponding neutral for external injection
  std::string limiting_species;
  /// Threshold density of the limiting species
  BoutReal limiting_species_threshold;
  /// Species whose depletion boosts this reaction's rate (empty string means no boost)
  std::string boost_species;
  /// Threshold density below which boost_species enhances the reaction rate
  BoutReal boost_species_threshold;
  /// Strategy to use when generating sources
  LowNSrcsStrategy strategy;

  /// Smoothly activate a rate over the first 1% of the fractional density difference
  static BoutReal fractional_gate(BoutReal difference);

  /// Calculate the external ion source for a pair with positive thresholds
  BoutReal paired_injection_rate(BoutReal ion_fraction, BoutReal neutral_fraction,
                                 BoutReal total_threshold) const;

  ///
  RateData get_rate_standard(GuardedOptions& state);
};

/**
 * @brief Construct a new Pseudo Reaction object
 *
 * @param options Options object
 * @param spec Typed pseudo-reaction configuration
 */
inline PseudoReaction::PseudoReaction(Options& options, const PseudoReactionSpec& spec)
    : Reaction(component_name, options, true), type(spec.type),
      external_src_mom_energy_enabled(spec.external_src_mom_energy_enabled),
      electron_species_for_ext_src(spec.electron_species_for_ext_src),
      density_threshold(spec.density_threshold), timescale(spec.timescale),
      target_species(spec.target_species), limiting_species(spec.limiting_species),
      limiting_species_threshold(spec.limiting_species_threshold),
      boost_species(spec.boost_species),
      boost_species_threshold(spec.boost_species_threshold),
      strategy(LowNSrcsStrategyFromString(spec.strategy)) {

  if (this->diagnose) {
    // Set up a diagnostic for the density source of the target (produced) species
    std::string diag_name =
        fmt::format("S{:s}_low-n_{:s}", this->target_species, toString(this->type));
    std::string description = fmt::format("Particle source of {:s} due to low-n {:s}",
                                          this->target_species, toString(this->type));
    std::string src_name = fmt::format("low_n_{:s}", toString(this->type));
    add_diagnostic(this->target_species, diag_name, description,
                   ReactionDiagnosticType::density_src, src_name, identity);
  }
}

// ===================== PseudoReaction member functions ======================

/**
 * @brief Return a smooth step from zero at a nonpositive difference to one at a 1% difference
 *
 * All derivatives vanish at the two endpoints of the transition
 */
inline BoutReal PseudoReaction::fractional_gate(BoutReal difference) {
  constexpr BoutReal width = 0.01;
  if (difference <= 0.0) {
    return 0.0;
  }
  if (difference >= width) {
    return 1.0;
  }
  const BoutReal rise = std::exp(-width / difference);
  const BoutReal fall = std::exp(-width / (width - difference));
  return rise / (rise + fall);
}

/**
 * @brief Calculate local ion injection from the fractional ion and neutral densities
 *
 * The total threshold is the sum of the thresholds of the ion and neutral species
 * Injection and the recombination budget evaluate this rate from the same densities
 */
inline BoutReal PseudoReaction::paired_injection_rate(BoutReal ion_fraction,
                                                      BoutReal neutral_fraction,
                                                      BoutReal total_threshold) const {
  const BoutReal ion_deficit = 1.0 - ion_fraction;
  const BoutReal neutral_deficit = 1.0 - neutral_fraction;
  const BoutReal injection_scale = 2.0 * total_threshold / this->timescale;
  return injection_scale * ion_deficit * fractional_gate(ion_deficit)
         * fractional_gate(neutral_deficit);
}

/**
 * @brief Calculate a rate using the 'standard' strategy.
 */
inline RateData PseudoReaction::get_rate_standard(GuardedOptions& state) {

  // Get target species density
  // Local variable to workaround gcc dangling ref false positive
  const GuardedOptions n_target_opt = state["species"][this->target_species]["density"];
  const Field3D& n_target = n_target_opt.GetRef<Field3D>();
  auto region = n_target.getRegion("RGN_NOBNDRY");

  // Initialise return object. Pass an empty vector of reactants to avoid constructing unnecessary
  // collisions frequency fields, which aren't set by pseudo-reactions.
  RateData result({});
  result.rate = zeroFrom(n_target);

  const bool has_limiting_species = !this->limiting_species.empty();
  // Association still needs an atom reference density when the atomic threshold is disabled
  const BoutReal limiting_threshold = this->type == PseudoReactionType::association
                                              && this->limiting_species_threshold <= 0.0
                                          ? this->density_threshold
                                          : this->limiting_species_threshold;
  if (!has_limiting_species || this->density_threshold <= 0.0
      || limiting_threshold <= 0.0) {
    // Relax the target deficit with e-folding time [timescale], before gates and boosts.
    //   (deficit = source = 0 when n_target >= n_thresh)
    BOUT_FOR(i, region) {
      const BoutReal n_deficit =
          std::max<BoutReal>(0.0, this->density_threshold - n_target[i]);
      result.rate[i] = n_deficit / this->timescale;
    }

    // Fractional densities are defined only for positive thresholds
    // In this branch, recombination uses the target deficit and any molecular boost
    if (has_limiting_species
        && (this->type == PseudoReactionType::ionization
            || this->type == PseudoReactionType::external_src)) {
      const GuardedOptions n_limiting_opt =
          state["species"][this->limiting_species]["density"];
      const Field3D& n_limiting = n_limiting_opt.GetRef<Field3D>();
      BOUT_FOR(i, region) {
        // Use saturated gate inputs when the threshold is zero
        BoutReal ratio = 1.0;
        if (this->limiting_species_threshold != 0.0) {
          ratio = n_limiting[i] / this->limiting_species_threshold;
        } else if (n_limiting[i] > 0.0) {
          ratio = 2.0;
        } else if (n_limiting[i] < 0.0) {
          ratio = 0.0;
        }
        if (this->type == PseudoReactionType::ionization) {
          result.rate[i] *= smooth_gate(ratio, 0.2);
        } else if (n_limiting[i] < this->limiting_species_threshold && ratio < 1.0) {
          result.rate[i] *=
              smooth_gate(2.0 - ratio, 0.2) / sigmoid_map(ratio, 0.01, 1.0, 0.01);
        } else {
          result.rate[i] = 0.0;
        }
      }
    }
  } else {
    // Local variable to workaround gcc dangling ref false positive
    const GuardedOptions n_limiting_opt =
        state["species"][this->limiting_species]["density"];
    const Field3D& n_limiting = n_limiting_opt.GetRef<Field3D>();
    if (this->type == PseudoReactionType::external_src) {
      // Inject only while both species are deficient
      const BoutReal total_threshold = this->density_threshold + limiting_threshold;
      BOUT_FOR(i, region) {
        result.rate[i] =
            paired_injection_rate(n_target[i] / this->density_threshold,
                                  n_limiting[i] / limiting_threshold, total_threshold);
      }
    } else {
      // Relax the difference in fractional densities on one quarter of the source timescale
      const int consumed = -this->parser->pop_change(this->limiting_species);
      const BoutReal stoichiometric_threshold =
          limiting_threshold + consumed * this->density_threshold;
      const BoutReal exchange_scale =
          4.0 * (this->density_threshold / stoichiometric_threshold) * limiting_threshold
          / this->timescale;
      BOUT_FOR(i, region) {
        const BoutReal target_fraction = n_target[i] / this->density_threshold;
        const BoutReal difference = n_limiting[i] / limiting_threshold - target_fraction;
        result.rate[i] = exchange_scale * difference * fractional_gate(difference)
                         * fractional_gate(1.0 - target_fraction);
      }
    }
  }

  // If this reaction has a boost species, modify the rate based on the level of its depletion.
  if (!this->boost_species.empty()) {
    // Local variable to workaround gcc dangling ref false positive
    const GuardedOptions n_boost_opt = state["species"][this->boost_species]["density"];
    const Field3D& n_boost = n_boost_opt.GetRef<Field3D>();
    BOUT_FOR(i, region) {
      const BoutReal thresh_ratio = n_boost[i] / this->boost_species_threshold;
      if (thresh_ratio < 1.0) {
        // The more deficient the boost species is, the further the rate is boosted
        // (Use a sigmoid between 0.01 and 1.0 for the inverse boost factor,
        // bounding the boost between 1 and 100 and avoiding division by zero)
        const BoutReal inv_boost_fac = sigmoid_map(thresh_ratio, 0.01, 1.0, 0.01);
        result.rate[i] /= inv_boost_fac;
      }
    }
  }

  if (this->type == PseudoReactionType::recombination && has_limiting_species
      && this->density_threshold > 0.0 && limiting_threshold > 0.0) {
    const GuardedOptions n_ion_opt = state["species"][this->limiting_species]["density"];
    const Field3D& n_ion = n_ion_opt.GetRef<Field3D>();
    const BoutReal total_threshold = this->density_threshold + limiting_threshold;
    constexpr BoutReal ion_reserve_fraction = 0.8;
    const BoutReal drawdown_scale = limiting_threshold / this->timescale;
    BOUT_FOR(i, region) {
      if (result.rate[i] > 0.0) {
        const BoutReal ion_fraction = n_ion[i] / limiting_threshold;
        const BoutReal neutral_fraction = n_target[i] / this->density_threshold;
        const BoutReal injection =
            paired_injection_rate(ion_fraction, neutral_fraction, total_threshold);
        // Spend at most the injection rate plus a smooth drawdown above the ion reserve
        const BoutReal surplus = ion_fraction - ion_reserve_fraction;
        const BoutReal budget =
            injection + drawdown_scale * surplus * fractional_gate(surplus);
        result.rate[i] = budget > 0.0 ? budget * std::tanh(result.rate[i] / budget) : 0.0;
      }
    }
  }

  // Set flag if all (rank-local) rates are zero so that Reaction transform can skip source term construction
  result.is_zero = std::all_of(region.begin(), region.end(),
                               [&](const auto& i) { return result.rate[i] == 0.0; });
  return result;
}

/**
 * @brief Get the rate for this pseudo-reaction based on the current simulation state.
 *
 * @param state GuardedOptions object containing the current state
 * @return RateData Calculated rate data for the pseudo-reaction
 */
inline RateData PseudoReaction::get_rate(GuardedOptions& state) {
  switch (this->strategy) {
  case LowNSrcsStrategy::standard:
    return get_rate_standard(state);
  default:
    throw std::runtime_error("Unknown low-n sources strategy [" + toString(this->strategy)
                             + "]");
  }
}

/**
 * @brief Addional sources for external injection pseudo-reactions.
 *
 * @details The external ion source abuses the reaction framework using a string like "ion -> 2ion".
 * Since the only reactant has a +ve population change, Reaction::transform_impl won't generate
 * momentum or energy sources. Add them here instead, unless they've been explicitly disabled.  If
 * ions are quasi-neutral and electron density is evolved, a corresponding electron source is added.
 *
 */
inline void PseudoReaction::transform_additional(GuardedOptions& state,
                                                 const RateData& rate_calc_results) {
  // Only external injection pseudo-reactions require any additional sources
  if (this->type != PseudoReactionType::external_src) {
    return;
  }
  const auto species = state["species"][this->target_species];

  // Add external electron density source, if needed (sims with quasineutral ions)
  if (!this->electron_species_for_ext_src.empty()) {
    const auto electrons = state["species"][this->electron_species_for_ext_src];
    const BoutReal electrons_per_ion =
        -get<BoutReal>(species["charge"]) / get<BoutReal>(electrons["charge"]);
    update_source<add<Field3D>>(state, this->electron_species_for_ext_src,
                                ReactionDiagnosticType::density_src,
                                electrons_per_ion * rate_calc_results.rate);
  }

  // Momentum and energy sources, if enabled
  if (this->external_src_mom_energy_enabled) {
    const Field3D momentum_source = rate_calc_results.rate * get<BoutReal>(species["AA"])
                                    * get<Field3D>(species["velocity"]);
    const Field3D energy_source =
        rate_calc_results.rate * (3. / 2) * get<Field3D>(species["temperature"]);
    update_source<add<Field3D>>(state, this->target_species,
                                ReactionDiagnosticType::momentum_src, momentum_source);
    update_source<add<Field3D>>(state, this->target_species,
                                ReactionDiagnosticType::energy_src, energy_source);
  }
}

} // namespace hermes

#endif // PSEUDO_REACTION_H
