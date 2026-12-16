#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "low_n_sources.hxx"
#include "species_parser.hxx"
#include "test_extras.hxx"
#include <bout/output.hxx>
#include <algorithm>
#include <cmath>
#include <utility>

using ReactionDefs = std::vector<hermes::LowNSources::ReactionDef>;

namespace bout {
namespace globals {
extern Mesh* mesh;
} // namespace globals
} // namespace bout

using namespace bout::globals;

// Fixed species names for all tests
const std::string atom_species = "d";
const std::string ion_species = "d+";
const std::string mol_species = "d2";

// Helper functions
namespace {

using LowNSourcesTest = FakeMeshFixture;

/**
 * @brief Generate an Options object with particular species density floors and other required params.
 *
 * @param atom_density_floor
 * @param ion_density_floor
 * @param molecule_density_floor
 * @return Options
 */
Options
make_test_options(BoutReal atom_density_floor, BoutReal ion_density_floor,
                  BoutReal molecule_density_floor,
                  const std::string& strategy = "standard",
                  const std::string& component_str = "e, low_n_sources, d, d+, d2") {
  Options options;
  options["units"]["eV"] = 1.0;
  options["units"]["seconds"] = 1.0;
  options["units"]["inv_meters_cubed"] = 1.0;

  options["hermes"]["components"] = component_str;

  options[ion_species]["AA"] = 2.0;
  options[atom_species]["AA"] = 2.0;
  options[mol_species]["AA"] = 4.0;
  options["e"]["AA"] = 1.0 / 1836.0;

  options[ion_species]["velocity"] = 1.0;
  options[atom_species]["velocity"] = 2.0;
  options[mol_species]["velocity"] = 3.0;

  options[ion_species]["temperature"] = 3.0;
  options[atom_species]["temperature"] = 2.0;
  options[mol_species]["temperature"] = 1.0;

  options[atom_species]["density_floor"] = atom_density_floor;
  options[ion_species]["density_floor"] = ion_density_floor;
  options[mol_species]["density_floor"] = molecule_density_floor;

  options["low_n_sources"]["floor_factor"] = 100.0;
  options["low_n_sources"]["timescale"] = 1.0;

  // Tests all assume 'standard' rate strategt for now.
  options["low_n_sources"]["strategy"] = strategy;

  return options;
}

/**
 * @brief Set up a state with fixed, uniform atom, ion, molecule and electron densities
 *
 * @param state
 * @param n_atom
 * @param n_ion
 * @param n_molecule
 * @param n_electron
 */
void set_state(Options& state, BoutReal n_atom, BoutReal n_ion, BoutReal n_molecule,
               BoutReal n_electron = 0.0) {
  state["units"]["eV"] = 1.0;
  state["units"]["seconds"] = 1.0;
  state["units"]["inv_meters_cubed"] = 1.0;

  Options& species = state["species"];
  species[atom_species]["density"] = Field3D(n_atom, mesh);
  species[atom_species]["temperature"] = Field3D(1.0, mesh);
  species[atom_species]["velocity"] = Field3D(2.0, mesh);
  species[atom_species]["AA"] = 2.0;

  species[ion_species]["density"] = Field3D(n_ion, mesh);
  species[ion_species]["temperature"] = Field3D(1.0, mesh);
  species[ion_species]["velocity"] = Field3D(1.0, mesh);
  species[ion_species]["AA"] = 2.0;

  species[mol_species]["density"] = Field3D(n_molecule, mesh);
  species[mol_species]["temperature"] = Field3D(1.0, mesh);
  species[mol_species]["velocity"] = Field3D(3.0, mesh);
  species[mol_species]["AA"] = 4.0;

  species["e"]["density"] = Field3D(n_electron, mesh);
  species["e"]["temperature"] = Field3D(1.0, mesh);
  species["e"]["AA"] = 5.446e-4;
}

// Get the first non boundary value from a Field3D
BoutReal first_interior_value(const Field3D& field) {
  auto region = field.getRegion("RGN_NOBNDRY");
  return field[*region.begin()];
}

} // namespace

/**
 * @brief Test that LowNSources generates the expected reaction definitions
 * @todo Move to anonymous namespace?
 *
 * @param species_masses Map of species_name -> species_mass (as strings)
 * @param expected Expected vector of reaction definitions
 */
void test_reaction_def_creation(const std::map<std::string, std::string>& species_masses,
                                const ReactionDefs& expected) {

  // Set up species components
  // "AA" is currently the only way to identify a component as a species; must be set
  Options options;
  // PseudoReaction inherits Reaction, which reads unit normalisations at construction.
  options["units"]["eV"] = 1.0;
  options["units"]["seconds"] = 1.0;
  options["units"]["inv_meters_cubed"] = 1.0;
  std::string component_names_str = "e, low_n_sources";
  for (const auto& [species, mass] : species_masses) {
    component_names_str += ", " + species;
    options[species]["AA"] = mass;
  }
  options["hermes"]["components"] = component_names_str;

  // Construct the component (disable output to prevent values being echoed to stdout)
  output_info.disable();
  hermes::LowNSources component("low_n_sources", options);
  output_info.enable();

  // Retrieve generated pairs
  ReactionDefs result = component.get_reaction_defs();
  // Call a second time to check caching mechanism
  result = component.get_reaction_defs();

  // Sort result, expected pairs before comparing
  std::sort(result.begin(), result.end());
  ReactionDefs expected_sorted = expected;
  std::sort(expected_sorted.begin(), expected_sorted.end());

  EXPECT_EQ(result, expected_sorted);
}

/**
 * @brief Test that LowNSources generates the expected reaction definitions for a variety of different species configurations
 *
 */
TEST(LowNSourcesConstructionTest, ConstructorBuildsOrderedPairsByElement) {

  // Ions, atom molecules for Deuterium, Tritium, Helium
  // => recombination, ionization, association, external_src for each isotope/element
  std::map<std::string, std::string> species_masses1 = {
      {"d+", "2.0"}, {"d", "2.0"},  {"d2", "4.0"},  {"d2+", "4.0"}, {"t+", "3.0"},
      {"t", "3.0"},  {"t2", "6.0"}, {"he+", "2.0"}, {"he", "2.0"},  {"he2", "4.0"}};
  ReactionDefs expected_pairs1({{"d+", "d", PseudoReactionType::recombination},
                                {"d", "d+", PseudoReactionType::ionization},
                                {"d", "d2", PseudoReactionType::association},
                                {"d2", "d2+", PseudoReactionType::ionization},
                                {"d2+", "d2", PseudoReactionType::external_src},
                                {"d2+", "d2", PseudoReactionType::recombination},
                                {"d+", "d", PseudoReactionType::external_src},
                                {"t+", "t", PseudoReactionType::recombination},
                                {"t", "t+", PseudoReactionType::ionization},
                                {"t", "t2", PseudoReactionType::association},
                                {"t+", "t", PseudoReactionType::external_src},
                                {"he+", "he", PseudoReactionType::recombination},
                                {"he", "he+", PseudoReactionType::ionization},
                                {"he", "he2", PseudoReactionType::association},
                                {"he+", "he", PseudoReactionType::external_src}});
  test_reaction_def_creation(species_masses1, expected_pairs1);

  // Ions only; Deuterium, Tritium, Helium
  // => external sources for each species
  std::map<std::string, std::string> species_masses2 = {
      {"d+", "2.0"}, {"t+", "3.0"}, {"he+", "2.0"}};
  ReactionDefs expected_pairs2({{"d+", "d+", PseudoReactionType::external_src},
                                {"t+", "t+", PseudoReactionType::external_src},
                                {"he+", "he+", PseudoReactionType::external_src}});
  test_reaction_def_creation(species_masses2, expected_pairs2);

  // Ions, atoms and molecules for Deuterium, ions and atoms only for Tritium
  // => no association reaction for Tritium
  std::map<std::string, std::string> species_masses3 = {
      {"h+", "1.0"}, {"h", "1.0"}, {"h2", "2.0"}, {"t+", "3.0"}, {"t", "3.0"}};
  ReactionDefs expected_pairs3({{"h+", "h", PseudoReactionType::recombination},
                                {"h", "h+", PseudoReactionType::ionization},
                                {"h", "h2", PseudoReactionType::association},
                                {"h+", "h", PseudoReactionType::external_src},
                                {"t+", "t", PseudoReactionType::recombination},
                                {"t", "t+", PseudoReactionType::ionization},
                                {"t+", "t", PseudoReactionType::external_src}});
  test_reaction_def_creation(species_masses3, expected_pairs3);

  // Possibly pathological cases
  // 1. no atomic species, only ions and molecules
  // => external source for each ion species
  std::map<std::string, std::string> species_masses4 = {
      {"h+", "1.0"}, {"h2", "2.0"}, {"d+", "2.0"}, {"d2", "4.0"}};
  ReactionDefs expected_pairs4({{"h+", "h+", PseudoReactionType::external_src},
                                {"d+", "d+", PseudoReactionType::external_src}});
  test_reaction_def_creation(species_masses4, expected_pairs4);

  // 2. Helium atoms and ions, Deuterium ions only
  // => external ion source only for Deuterium
  // => external ion source + recombination + ionization for Helium
  std::map<std::string, std::string> species_masses5 = {
      {"he+", "2.0"}, {"he", "2.0"}, {"d+", "2.0"}};
  ReactionDefs expected_pairs5({{"he+", "he", PseudoReactionType::recombination},
                                {"he", "he+", PseudoReactionType::ionization},
                                {"he+", "he", PseudoReactionType::external_src},
                                {"d+", "d+", PseudoReactionType::external_src}});
  test_reaction_def_creation(species_masses5, expected_pairs5);

  // Check that ions with charges < 0 or > 1 are ignored (for now).
  auto species_masses6 = species_masses2;
  species_masses6.emplace("he+2", "4.0");
  species_masses6.emplace("he-", "4.0");
  test_reaction_def_creation(species_masses6, expected_pairs2);
}

TEST_F(LowNSourcesTest, DiagnosticsWrittenToOutput) {
  // Create a component with diagnostics enabled
  BoutReal nfloor = 1e-7;
  Options options = make_test_options(nfloor, nfloor, nfloor);
  options["low_n_sources"]["diagnose"] = true;
  hermes::LowNSources component("low_n_sources", options);

  // The species, src_type pairs corresponding to each expected diagnostic
  std::vector<std::tuple<std::string, PseudoReactionType>> expected_src_defs = {
      {mol_species, PseudoReactionType::association},
      {atom_species, PseudoReactionType::recombination},
      {ion_species, PseudoReactionType::ionization},
      {ion_species, PseudoReactionType::external_src},
  };

  // Call transform, then outputVars
  Options state;
  set_state(state, nfloor, nfloor, nfloor);
  component.transform(state);
  Options output;
  component.outputVars(output);

  // Check that all expected diagnostics exist
  for (const auto& [species, reaction_type] : expected_src_defs) {
    std::string diag_name =
        fmt::format("S{:s}_low-n_{:s}", species, toString(reaction_type));
    ASSERT_TRUE(output.isSet(diag_name))
        << "Expected diagnostic [" << diag_name << "] not set in output state";
  }
}

/**
 * @brief Test that an exception is thrown if an invalid strategy string is provided
 *
 */
TEST_F(LowNSourcesTest, FailOnInvalidStrategy) {
  const BoutReal nfloor = 1e-7;

  // Check that an invalid strategy string throws at construction
  Options options_invalid_strat =
      make_test_options(nfloor, nfloor, nfloor, "does_not_exist");
  EXPECT_THROW(hermes::LowNSources component("low_n_sources", options_invalid_strat),
               BoutException);
}

/**
 * @brief Test that sources are zero when densities are all above thresholds
 */
TEST_F(LowNSourcesTest, NoSrcsAboveThreshold) {
  // Set the same floor for all species
  const BoutReal nfloor = 1e-7;
  Options options = make_test_options(nfloor, nfloor, nfloor);
  hermes::LowNSources component("low_n_sources", options);

  // Set all densities well above the threshold and call transform
  const BoutReal nth = nfloor * options["low_n_sources"]["floor_factor"].as<BoutReal>();
  Options state;
  set_state(state, 10 * nth, 10 * nth, 10 * nth);
  component.transform(state);

  // Source fields should be unset if the low-n sources didn't trigger.
  for (const auto& species : {atom_species, ion_species, mol_species}) {
    for (const auto& source : {"density_source", "momentum_source", "energy_source"}) {
      EXPECT_FALSE(state["species"][species].isSet(source));
    }
  }
}

/**
 * @brief Check that the (ion) density source increases in magnitude the further you get below the density threshold.
 * @details Sets up two states with varying degrees of ion deficits and one with no deficit, then compare the source sizes.
 * Also implicitly checks that densities of exactly zero trigger the sources.
 *
 */
TEST_F(LowNSourcesTest, LargerDensityDeficitGivesLargerSource) {
  // Configuration with single density floor for all species
  const BoutReal nfloor = 1e-7;
  Options options = make_test_options(nfloor, nfloor, nfloor);
  hermes::LowNSources component("low_n_sources", options);

  // Set (uniform) atomic, molecular densities well above their respective thresholds
  const BoutReal nth = nfloor * options["low_n_sources"]["floor_factor"].as<BoutReal>();
  const BoutReal natom = 10 * nth;
  const BoutReal nmol = 10 * nth;

  // Low ion density case
  Options state_low_nion;
  const BoutReal low_nion = 0.5 * nth;
  set_state(state_low_nion, natom, low_nion, nmol);
  component.transform(state_low_nion);
  const Field3D src_low_nion =
      get<Field3D>(state_low_nion["species"][ion_species]["density_source"]);

  // Very low ion density case
  Options state_vlow_nion;
  const BoutReal vlow_nion = 0.1 * nth;
  set_state(state_vlow_nion, natom, vlow_nion, nmol);
  component.transform(state_vlow_nion);
  const Field3D src_vlow_nion =
      get<Field3D>(state_vlow_nion["species"][ion_species]["density_source"]);

  // The source term should be larger for the state with the very low ion density
  EXPECT_GT(first_interior_value(src_vlow_nion), first_interior_value(src_low_nion));

  // Zero ion density case
  Options state_zero_nion;
  const BoutReal zero_nion = 0.0;
  set_state(state_zero_nion, natom, zero_nion, nmol);
  component.transform(state_zero_nion);
  const Field3D src_zero_nion =
      get<Field3D>(state_zero_nion["species"][ion_species]["density_source"]);

  // The logic should still apply at ZERO ion density (although the boost factor is limited to avoid div zero)
  EXPECT_GT(first_interior_value(src_zero_nion), first_interior_value(src_vlow_nion));
}

/**
 * @brief Check that source sizes are as expected when the atom and molecule densities are low
 *  (i.e. when the external source is off, and particle number is conserved.)
 */
TEST_F(LowNSourcesTest, ParticleConservingSourceMagnitudes) {
  // Set up a component; same floor for all species
  const BoutReal nfloor = 1e-7;
  Options options = make_test_options(nfloor, nfloor, nfloor);
  hermes::LowNSources component("low_n_sources", options);

  // Same density threshold for all species
  const BoutReal nth = nfloor * options["low_n_sources"]["floor_factor"].as<BoutReal>();

  // Set up state with ions above threshold, atoms and molecules below
  const BoutReal natom = 0.5 * nth;
  const BoutReal nmol = 0.1 * nth;
  const BoutReal nion = 2 * nth;
  Options state;
  set_state(state, natom, nion, nmol);

  // Expected source sizes.
  // Note that target species population changes are +1 for all pseudo-reactions, so density_src == rate
  const BoutReal timescale = options["low_n_sources"]["timescale"].as<BoutReal>();
  // Recombination restores atoms, boosted the further molecules fall below their own
  // threshold (boost factor clamped to avoid divide-by-zero, as in the production code)
  const BoutReal mol_thresh_ratio = nmol / nth;
  const BoutReal inv_boost =
      0.01 + 0.99 / (1.0 + std::exp(-(mol_thresh_ratio - 0.505) / 0.01));
  const BoutReal recomb_boost_fac = 1.0 / inv_boost;
  const BoutReal boosted_recombination =
      2.0 * (nion - natom) / timescale * recomb_boost_fac;
  const BoutReal budget = (nion - 0.8 * nth) / timescale;
  const BoutReal recomb_rate = budget * std::tanh(boosted_recombination / budget);
  // Ions are depleted by recombination
  const BoutReal expected_ion_source = -recomb_rate;
  // Association responds to the difference in fractional atom and molecule densities
  const BoutReal expected_mol_source = 4.0 * (natom - nmol) / (3.0 * timescale);
  // Atoms are boosted by recombination, but depleted by association - need to subtract the molecule source
  //  (association consumes two atoms to make one molecule, so the atom loss is 2x the molecule source)
  const BoutReal atom_loss_to_association = 2 * expected_mol_source;
  BoutReal expected_atom_source = recomb_rate - atom_loss_to_association;

  // Transform and extract sources
  component.transform(state);
  const Field3D ion_source =
      get<Field3D>(state["species"][ion_species]["density_source"]);
  const Field3D atom_source =
      get<Field3D>(state["species"][atom_species]["density_source"]);
  const Field3D mol_source =
      get<Field3D>(state["species"][mol_species]["density_source"]);

  // Check source sizes at first interior point (sources are spatially uniform by construction)
  EXPECT_DOUBLE_EQ(first_interior_value(ion_source), expected_ion_source);
  EXPECT_DOUBLE_EQ(first_interior_value(mol_source), expected_mol_source);
  EXPECT_DOUBLE_EQ(first_interior_value(atom_source), expected_atom_source);
}

/**
 * @brief Check association at zero donor density, equal fractions and a positive drive
 */
TEST_F(LowNSourcesTest, AssociationRequiresHigherAtomicFraction) {
  auto options = make_test_options(1e-7, 1e-7, 2e-7, "standard", "low_n_sources, d, d2");
  hermes::LowNSources component("low_n_sources", options);
  const BoutReal atom_threshold =
      1e-7 * options["low_n_sources"]["floor_factor"].as<BoutReal>();
  const BoutReal timescale = options["low_n_sources"]["timescale"].as<BoutReal>();
  for (const BoutReal atom_fraction : {0.0, 0.25, 0.5}) {
    SCOPED_TRACE(atom_fraction);
    Options state;
    set_state(state, atom_fraction * atom_threshold, 0.0, 0.5 * atom_threshold);
    component.transform(state);
    auto& atom = state["species"][atom_species];
    auto& molecule = state["species"][mol_species];
    if (atom_fraction <= 0.25) {
      EXPECT_FALSE(atom.isSet("density_source"));
      EXPECT_FALSE(molecule.isSet("density_source"));
    } else {
      const BoutReal expected_rate = 0.4 * atom_threshold / timescale;
      EXPECT_NEAR(first_interior_value(get<Field3D>(molecule["density_source"])),
                  expected_rate, 1e-15);
      EXPECT_NEAR(first_interior_value(get<Field3D>(atom["density_source"])),
                  -2.0 * expected_rate, 1e-15);
    }
  }
}

/**
 * @brief Check the sizes of momentum and energy sources generated by LowNSources.
 * Only trigger association, for now, to keep things simple.
 *
 */
TEST_F(LowNSourcesTest, MomentumEnergySources) {
  // Set up a component; same floor for all species
  const BoutReal nfloor = 1e-7;
  Options options = make_test_options(nfloor, nfloor, nfloor);
  hermes::LowNSources component("low_n_sources", options);

  // Same density threshold for all species
  const BoutReal nth = nfloor * options["low_n_sources"]["floor_factor"].as<BoutReal>();

  // Set up state with only molecules below threshold; only association will be triggered
  const BoutReal natom = 2 * nth;
  const BoutReal nmol = 0.5 * nth;
  const BoutReal nion = 2 * nth;
  Options state;
  set_state(state, natom, nion, nmol);

  // Calc expected source sizes
  BoutReal expected_rate =
      4.0 * (natom - nmol) / (3.0 * options["low_n_sources"]["timescale"].as<BoutReal>());
  const int atom_pop_change = -2;
  const int mol_pop_change = 1;
  const BoutReal atom_mass = get<BoutReal>(state["species"][atom_species]["AA"]);
  const Field3D atom_vel = get<Field3D>(state["species"][atom_species]["velocity"]);
  const Field3D atom_temp = get<Field3D>(state["species"][atom_species]["temperature"]);
  const Field3D mol_vel = get<Field3D>(state["species"][mol_species]["velocity"]);
  const Field3D mol_temp = get<Field3D>(state["species"][mol_species]["temperature"]);

  BoutReal expected_atom_density_src = atom_pop_change * expected_rate;
  BoutReal expected_atom_momentum_src =
      expected_atom_density_src * atom_mass * first_interior_value(atom_vel);
  BoutReal expected_atom_energy_src =
      expected_atom_density_src * 1.5 * first_interior_value(atom_temp);
  BoutReal expected_mol_density_src = mol_pop_change * expected_rate;
  BoutReal expected_mol_momentum_src = -expected_atom_momentum_src;
  BoutReal expected_mol_energy_src = -expected_atom_energy_src;

  // Transform and extract atomic and molecular density, momentum, energy sources
  component.transform(state);
  const Field3D atom_density_src =
      get<Field3D>(state["species"][atom_species]["density_source"]);
  const Field3D atom_momentum_src =
      get<Field3D>(state["species"][atom_species]["momentum_source"]);
  const Field3D atom_energy_src =
      get<Field3D>(state["species"][atom_species]["energy_source"]);
  const Field3D mol_density_src =
      get<Field3D>(state["species"][mol_species]["density_source"]);
  const Field3D mol_momentum_src =
      get<Field3D>(state["species"][mol_species]["momentum_source"]);
  const Field3D mol_energy_src =
      get<Field3D>(state["species"][mol_species]["energy_source"]);

  // None of the sources should be zero
  EXPECT_FALSE(IsFieldEqual(atom_density_src, 0.0, "RGN_NOBNDRY"));
  EXPECT_FALSE(IsFieldEqual(atom_momentum_src, 0.0, "RGN_NOBNDRY"));
  EXPECT_FALSE(IsFieldEqual(atom_energy_src, 0.0, "RGN_NOBNDRY"));
  EXPECT_FALSE(IsFieldEqual(mol_density_src, 0.0, "RGN_NOBNDRY"));
  EXPECT_FALSE(IsFieldEqual(mol_momentum_src, 0.0, "RGN_NOBNDRY"));
  EXPECT_FALSE(IsFieldEqual(mol_energy_src, 0.0, "RGN_NOBNDRY"));

  // Check source sizes at first interior point (sources are spatially uniform by construction)
  EXPECT_DOUBLE_EQ(first_interior_value(atom_density_src), expected_atom_density_src);
  EXPECT_DOUBLE_EQ(first_interior_value(atom_momentum_src), expected_atom_momentum_src);
  EXPECT_DOUBLE_EQ(first_interior_value(atom_energy_src), expected_atom_energy_src);
  EXPECT_DOUBLE_EQ(first_interior_value(mol_density_src), expected_mol_density_src);
  EXPECT_DOUBLE_EQ(first_interior_value(mol_momentum_src), expected_mol_momentum_src);
  EXPECT_DOUBLE_EQ(first_interior_value(mol_energy_src), expected_mol_energy_src);
}

/**
 * @brief Check that momentum and energy for external ion sources have the correct magnitudes
 * and that they are disabled if `external_src_mom_energy_enabled=false`.
 */
TEST_F(LowNSourcesTest, ExternalSourceMomentumAndEnergyFollowConfig) {
  const BoutReal nfloor = 1.0;
  const BoutReal floor_factor = 4.0;
  const BoutReal timescale = 2.0;
  const BoutReal ion_density = 0.0;
  const BoutReal ion_mass = 2.0;
  const BoutReal ion_velocity = 3.0;
  const BoutReal ion_temperature = 6.0;
  // Include ions only
  Options options =
      make_test_options(nfloor, nfloor, nfloor, "standard", "low_n_sources, d+");
  options["low_n_sources"]["floor_factor"].force(floor_factor);
  options["low_n_sources"]["timescale"].force(timescale);
  for (const bool mom_energy_srcs_enabled : {true, false}) {
    SCOPED_TRACE(mom_energy_srcs_enabled);
    options["low_n_sources"]["external_src_mom_energy_enabled"].force(
        mom_energy_srcs_enabled);
    hermes::LowNSources component("low_n_sources", options);

    // Set up a depleted ion state with non-zero velocity and temperature.
    Options state;
    set_state(state, 0.0, ion_density, 0.0);
    auto& ion = state["species"][ion_species];
    ion["AA"].force(ion_mass);
    ion["velocity"].force(Field3D(ion_velocity, mesh));
    ion["temperature"].force(Field3D(ion_temperature, mesh));
    ion["momentum_source"] = Field3D(0.0, mesh);
    ion["energy_source"] = Field3D(0.0, mesh);

    // Run transform
    component.transform(state);

    // Expected source magnitudes
    const BoutReal expected_density_source =
        (nfloor * floor_factor - ion_density) / timescale;
    const BoutReal expected_momentum_source =
        expected_density_source * ion_mass * ion_velocity;
    const BoutReal expected_energy_source =
        expected_density_source * 1.5 * ion_temperature;

    // Mom/energy sources must have the expected values when enabled, zero otherwise
    EXPECT_TRUE(IsFieldEqual(getNonFinal<Field3D>(ion["momentum_source"]),
                             mom_energy_srcs_enabled ? expected_momentum_source : 0.0,
                             "RGN_NOBNDRY"));
    EXPECT_TRUE(IsFieldEqual(getNonFinal<Field3D>(ion["energy_source"]),
                             mom_energy_srcs_enabled ? expected_energy_source : 0.0,
                             "RGN_NOBNDRY"));
  }
}

/**
 * @brief Check that pseudo-ionisation and recombination use the configured electron name
 */
TEST_F(LowNSourcesTest, PseudoReactionsUseConfiguredElectronSpecies) {
  constexpr BoutReal density_floor = 1.0;
  constexpr BoutReal molecule_density = 0.0;
  const std::string electron_names[] = {"e", "e-", "ebeam"};
  for (const auto& electron : electron_names) {
    // Set up options with the named electron species and instantiate the component
    SCOPED_TRACE(electron);
    auto options = make_test_options(density_floor, density_floor, density_floor,
                                     "standard", "low_n_sources, d, d+, " + electron);
    const BoutReal electron_mass = options["e"]["AA"].as<BoutReal>();
    options[electron]["AA"].force(electron_mass);
    const auto& lownsrc_options = options["low_n_sources"];
    const BoutReal density_threshold =
        density_floor * lownsrc_options["floor_factor"].as<BoutReal>();
    const BoutReal density_above_threshold = 2.0 * density_threshold;
    const BoutReal density_below_threshold = 0.75 * density_threshold;
    const BoutReal timescale = lownsrc_options["timescale"].as<BoutReal>();
    const BoutReal exchange =
        2.0 * (density_above_threshold - density_below_threshold) / timescale;
    const BoutReal budget =
        (density_above_threshold - 0.8 * density_threshold) / timescale;
    const BoutReal recombination = budget * std::tanh(exchange / budget);
    hermes::LowNSources component("low_n_sources", options);

    // Test scenarios
    // 1. Ionization enabled: atom density above threshold, ion density below threshold
    // 2. Recombination enabled: atom density below threshold, ion density above threshold
    for (const bool ionizing : {true, false}) {
      SCOPED_TRACE(ionizing);
      Options state;
      const BoutReal atom_density =
          ionizing ? density_above_threshold : density_below_threshold;
      const BoutReal ion_density =
          ionizing ? density_below_threshold : density_above_threshold;
      set_state(state, atom_density, ion_density, molecule_density);
      auto& species = state["species"];
      component.transform(state);

      const BoutReal expected = ionizing ? exchange : -recombination;
      EXPECT_TRUE(IsFieldEqual(getNonFinal<Field3D>(species[electron]["density_source"]),
                               expected, "RGN_NOBNDRY"));
      EXPECT_TRUE(
          IsFieldEqual(getNonFinal<Field3D>(species[ion_species]["density_source"]),
                       expected, "RGN_NOBNDRY"));
      // Only the in-use electron species should have a density source set
      for (const auto& other : electron_names) {
        if (other != electron) {
          EXPECT_FALSE(species[other]["density_source"].isSet());
        }
      }
      // No momentum or energy sources set for electrons
      EXPECT_FALSE(species[electron]["momentum_source"].isSet());
      EXPECT_FALSE(species[electron]["energy_source"].isSet());
    }
  }
}

/**
 * @brief Check that quasineutral ion injection requires evolved electron density
 */
TEST_F(LowNSourcesTest, QuasineutralIonInjectionRequiresEvolvedElectrons) {
  auto options = make_test_options(1.0, 1.0, 1.0, "standard", "low_n_sources, d+, e");
  options[ion_species]["type"] = "quasineutral";
  EXPECT_THROW(hermes::LowNSources("low_n_sources", options), BoutException);
  options["e"]["type"] = "evolve_density";
  EXPECT_NO_THROW(hermes::LowNSources("low_n_sources", options));
}

/**
 * @brief Check the paired external source and exchange for depleted ions
 */
TEST_F(LowNSourcesTest, EffectOfExternalIonSource) {
  // Set up a component; same floor for all species
  const BoutReal nfloor = 1e-7;
  Options options = make_test_options(nfloor, nfloor, nfloor);
  hermes::LowNSources component("low_n_sources", options);

  // Same density threshold for all species
  const BoutReal nth = nfloor * options["low_n_sources"]["floor_factor"].as<BoutReal>();
  const BoutReal timescale = options["low_n_sources"]["timescale"].as<BoutReal>();

  // Ion density is always below threshold, molecules always above.
  const BoutReal nion = 0.5 * nth;
  const BoutReal nmol = 10 * nth;
  for (const auto& [atom_fraction, injection_gate] :
       {std::make_pair(1.5, 0.0), std::make_pair(1.0, 0.0), std::make_pair(0.995, 0.5),
        std::make_pair(0.75, 1.0), std::make_pair(0.25, 1.0)}) {
    SCOPED_TRACE(atom_fraction);
    const BoutReal natom = atom_fraction * nth;
    Options state;
    set_state(state, natom, nion, nmol);
    component.transform(state);
    const BoutReal ion_source = first_interior_value(
        get<Field3D>(state["species"][ion_species]["density_source"]));
    const BoutReal atom_source = first_interior_value(
        get<Field3D>(state["species"][atom_species]["density_source"]));

    const BoutReal injection = 4.0 * (nth - nion) / timescale * injection_gate;
    BoutReal exchange = 2.0 * (natom - nion) / timescale;
    if (exchange < 0.0) {
      exchange = injection * std::tanh(exchange / injection);
    }
    EXPECT_NEAR(atom_source, -exchange, 1e-15);
    EXPECT_NEAR(ion_source, exchange + injection, 1e-15);
  }
}

/**
 * @brief Check the boosted recombination budget below the ion reserve and without injection
 */
TEST_F(LowNSourcesTest, RecombinationUsesInjectionAndIonSurplus) {
  constexpr BoutReal nfloor = 1e-7;
  auto options = make_test_options(nfloor, nfloor, nfloor);
  hermes::LowNSources component("low_n_sources", options);
  const BoutReal nth = nfloor * options["low_n_sources"]["floor_factor"].as<BoutReal>();
  const BoutReal timescale = options["low_n_sources"]["timescale"].as<BoutReal>();

  for (const auto& [ion_fraction, injection, budget] :
       {std::make_tuple(0.6, 1.6, 1.6), std::make_tuple(0.8, 0.8, 0.8),
        std::make_tuple(0.9, 0.4, 0.5), std::make_tuple(1.0, 0.0, 0.2)}) {
    SCOPED_TRACE(ion_fraction);
    Options state;
    set_state(state, 0.5 * nth, ion_fraction * nth, 0.0);
    component.transform(state);
    const BoutReal ion_source = first_interior_value(
        get<Field3D>(state["species"][ion_species]["density_source"]));
    // Association transfers atoms to molecules without contributing to the ion source
    const BoutReal recombination = injection - ion_source * timescale / nth;
    EXPECT_NEAR(recombination, budget, 1e-9);
    EXPECT_GT(recombination, 0.0);
    if (ion_fraction <= 0.8) {
      EXPECT_GE(ion_source * timescale / nth, -1e-14);
    }
  }
}

/**
 * @brief Check that a zero neutral threshold retains deficit-based ionisation
 */
TEST_F(LowNSourcesTest, ZeroNeutralThreshold) {
  auto options =
      make_test_options(0.0, 1e-7, 1e-7, "standard", "e, low_n_sources, d, d+");
  hermes::LowNSources component("low_n_sources", options);
  const BoutReal nth = 1e-7 * options["low_n_sources"]["floor_factor"].as<BoutReal>();
  const BoutReal timescale = options["low_n_sources"]["timescale"].as<BoutReal>();
  Options state;
  set_state(state, nth, 0.5 * nth, 0.0);
  component.transform(state);

  const BoutReal expected = 0.5 * nth / timescale;
  const Field3D ion_source =
      get<Field3D>(state["species"][ion_species]["density_source"]);
  const Field3D atom_source =
      get<Field3D>(state["species"][atom_species]["density_source"]);
  EXPECT_NEAR(first_interior_value(ion_source), expected, 1e-15);
  EXPECT_NEAR(first_interior_value(atom_source), -expected, 1e-15);
}
