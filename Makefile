CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra
PYTHON ?= python3
BUILD := build
PDF := output/pdf/atg-collatz.pdf
FOLLOWUP := output/pdf/shift-overlap.pdf
CANCELLATION := output/pdf/cancellation.pdf
LIFT := output/pdf/lifted-cancellation.pdf
ENDPOINTS := output/pdf/endpoint-collisions.pdf
NINTH := output/pdf/ninth-moment.pdf
COMMON := output/pdf/common-remainder.pdf
INCREMENTS := output/pdf/joint-increments.pdf
SHARED := output/pdf/shared-digits.pdf
CARRIES := output/pdf/carry-signs.pdf
LIFT_RANKS := output/pdf/lift-ranks.pdf
JOINT_PRODUCT := output/pdf/joint-product.pdf
QUOTIENTS := output/pdf/quotient-populations.pdf
HISTORIES := output/pdf/surviving-lifts.pdf
FORECASTS := output/pdf/quotient-forecasts.pdf
RETURNS := output/pdf/returns.pdf
PHASES := output/pdf/phases.pdf
RESOLUTIONS := output/pdf/resolutions.pdf
SOLENOID := output/pdf/solenoid.pdf
SCALES := output/pdf/scales.pdf
PRECISION := output/pdf/precision.pdf
AVERAGE := output/pdf/average.pdf
SUFFIX := output/pdf/suffix.pdf
RECOVERY := output/pdf/recovery.pdf
ISLAND := output/pdf/island.pdf
BIN_OCCUPANCY := output/pdf/bin-occupancy.pdf
AGGREGATE_MASS := output/pdf/aggregate-mass.pdf
REFERENCE_RATIOS := output/pdf/reference-ratios.pdf
GLOBAL_COMPATIBILITY := output/pdf/global-compatibility.pdf
VARYING_PARTNERS := output/pdf/varying-partners.pdf
QUOTIENT_GRIDS := output/pdf/quotient-grids.pdf
TREE_DIFFERENCES := output/pdf/tree-differences.pdf
RANK_TREES := output/pdf/rank-trees.pdf
MATCHED_CARRIES := output/pdf/matched-carries.pdf
TRIPLE_CARRIES := output/pdf/triple-carries.pdf
SEPARATED := output/pdf/separated.pdf
ODD_QUEUES := output/pdf/odd-queues.pdf
CARRY_WINDOWS := output/pdf/carry-windows.pdf
PARITY_RESIDENCE := output/pdf/parity-residence.pdf
DIVISORS := output/pdf/divisor-lists.pdf
STRIDE := output/pdf/stride.pdf
RECURRENCE := output/pdf/recurrence.pdf
COLLISION_ENERGY := output/pdf/collision-energy.pdf
CROSS_HISTORIES := output/pdf/cross-histories.pdf
STABLE_BANDS := output/pdf/stable-bands.pdf
KEY_LISTS := output/pdf/key-lists.pdf
JOINT_SUPPORT := output/pdf/joint-support.pdf
FAMILY_FREQUENCY := output/pdf/family-frequency.pdf
TRIPLE_FORMS := output/pdf/triple-forms.pdf
RECTANGLE_PAIRS := output/pdf/rectangle-pairs.pdf
SEVEN_RETURNS := output/pdf/seven-returns.pdf
GRID_CAPACITY := output/pdf/grid-capacity.pdf
BIN_RETURNS := output/pdf/bin-returns.pdf
PAIR_TRANSFER := output/pdf/pair-transfer.pdf
TERMINAL_CORES := output/pdf/terminal-cores.pdf
WINDOW_FIBERS := output/pdf/window-fibers.pdf
RENEWAL_INTERVALS := output/pdf/renewal-intervals.pdf
TRANSLATION := output/pdf/translation-entropy.pdf
READING := output/pdf/reading-equation-14.pdf
FILTERS := output/pdf/anchor-probabilities.pdf
RECURRING := output/pdf/recurring-differences.pdf
BINS := output/pdf/bin-populations.pdf
SCATTERED := output/pdf/scattered-bins.pdf
LINKS := output/pdf/link-windows.pdf
COMPLETIONS := output/pdf/fixed-completions.pdf
ANCHORS := output/pdf/anchor-translations.pdf
COMPATIBLE := output/pdf/compatible-suffixes.pdf

.PHONY: resolutions check-resolutions reproduce-resolutions
.PHONY: phases check-phases reproduce-phases
.PHONY: returns check-returns reproduce-returns
.PHONY: solenoid check-solenoid
.PHONY: scales reproduce-scales cross-check-scales check-scales
.PHONY: precision reproduce-precision average reproduce-average cross-check-average suffix reproduce-suffix cross-check-suffix recovery reproduce-recovery island reproduce-island cross-check-island bin-occupancy reproduce-bin-occupancy aggregate-mass reproduce-aggregate-mass reference-ratios reproduce-reference-ratios global-compatibility reproduce-global-compatibility varying-partners reproduce-varying-partners quotient-grids reproduce-quotient-grids tree-differences reproduce-tree-differences rank-trees reproduce-rank-trees matched-carries reproduce-matched-carries triple-carries reproduce-triple-carries separated reproduce-separated odd-queues reproduce-odd-queues carry-windows reproduce-carry-windows parity-residence reproduce-parity-residence divisor-lists reproduce-divisor-lists stride reproduce-stride recurrence reproduce-recurrence collision-energy reproduce-collision-energy cross-histories reproduce-cross-histories stable-bands reproduce-stable-bands key-lists reproduce-key-lists joint-support reproduce-joint-support family-frequency reproduce-family-frequency triple-forms reproduce-triple-forms rectangle-pairs reproduce-rectangle-pairs seven-returns reproduce-seven-returns grid-capacity reproduce-grid-capacity bin-returns reproduce-bin-returns pair-transfer reproduce-pair-transfer terminal-cores reproduce-terminal-cores window-fibers reproduce-window-fibers renewal-intervals reproduce-renewal-intervals translation reproduce-translation reading filters reproduce-filters recurring reproduce-recurring bins reproduce-bins scattered reproduce-scattered links reproduce-links completions reproduce-completions anchors reproduce-anchors compatible reproduce-compatible forecasts reproduce-balanced histories reproduce-histories quotients reproduce-quotients joint-product reproduce-height lift-ranks reproduce-lift-ranks carries reproduce-carries shared reproduce-shared check reproduce reproduce-overlap reproduce-profile reproduce-intersections reproduce-lift reproduce-endpoints reproduce-ninth reproduce-sieve reproduce-common reproduce-common-search reproduce-increments increments common ninth note followup cancellation lift endpoints all
all: check note
check:
	$(PYTHON) src/check_collatz.py
	$(PYTHON) src/check_overlap.py
	$(PYTHON) src/check_cancellation.py
	$(PYTHON) src/check_lift.py
	$(PYTHON) src/check_endpoints.py
	$(PYTHON) src/check_ninth.py
	$(PYTHON) src/check_sieve.py
	$(PYTHON) src/check_common.py
	$(PYTHON) src/check_increments.py
	$(PYTHON) src/check_shared.py
	$(PYTHON) src/check_carries.py
	$(PYTHON) src/check_lift_ranks.py
	$(PYTHON) src/check_height.py
	$(PYTHON) src/check_quotients.py
	$(PYTHON) src/check_history.py
	$(PYTHON) src/check_balanced.py
	$(PYTHON) src/check_compatible.py
	$(PYTHON) src/check_anchor.py
	$(PYTHON) src/check_completions.py
	$(PYTHON) src/check_links.py
	$(PYTHON) src/check_scattered.py
	$(PYTHON) src/check_bins.py
	$(PYTHON) src/check_recurring.py
	$(PYTHON) src/check_anchor_filters.py
	$(PYTHON) src/check_reading.py
	$(PYTHON) src/check_translation.py
	$(PYTHON) src/check_renewal_intervals.py
	$(PYTHON) src/check_window_fibers.py
	$(PYTHON) src/check_terminal_cores.py
	$(PYTHON) src/check_pair_transfer.py
	$(PYTHON) src/check_bin_returns.py
	$(PYTHON) src/check_grid_capacity.py
	$(PYTHON) src/check_seven_returns.py
	$(PYTHON) src/check_rectangle_pairs.py
	$(PYTHON) src/check_triple_forms.py
	$(PYTHON) src/check_family_frequency.py
	$(PYTHON) src/check_joint_support.py
	$(PYTHON) src/check_key_lists.py
	$(PYTHON) src/check_stable_bands.py
	$(PYTHON) src/check_cross_histories.py
	$(PYTHON) src/check_collision_energy.py
	$(PYTHON) src/check_recurrence.py
	$(PYTHON) src/check_stride.py
	$(PYTHON) src/check_divisor_lists.py
	$(PYTHON) src/check_parity_residence.py
	$(PYTHON) src/check_carry_windows.py
	$(PYTHON) src/check_odd_queues.py
	$(PYTHON) src/check_separated.py
	$(PYTHON) src/check_triple_carries.py
	$(PYTHON) src/matching_depth.py
	$(PYTHON) src/check_matched_carries.py
	$(PYTHON) src/check_rank_trees.py
	$(PYTHON) src/check_tree_differences.py
	$(PYTHON) src/relaxed_tails.py
	$(PYTHON) src/check_quotient_grids.py
	$(PYTHON) src/check_quotient_faces.py
	$(PYTHON) src/check_varying_partners.py
	$(PYTHON) src/check_partner_witness.py
	$(PYTHON) src/check_partner_construction.py
	$(PYTHON) src/check_quotient_precision.py
	$(PYTHON) src/check_quotient_compatibility.py
	$(PYTHON) src/check_reference_ratios.py
	$(PYTHON) src/check_reference_addresses.py
	$(PYTHON) src/check_aggregate_mass.py
	$(PYTHON) src/check_aggregate_depth.py
	$(PYTHON) src/check_bin_occupancy.py
	$(PYTHON) src/check_occupancy_seed.py
	$(PYTHON) src/check_island.py
	$(PYTHON) src/check_recovery.py
	$(PYTHON) src/check_suffix.py
	$(PYTHON) src/check_average.py
	$(PYTHON) src/check_precision.py
	$(PYTHON) src/check_scales.py
	$(PYTHON) src/check_solenoid.py
	$(PYTHON) src/check_returns.py
	$(PYTHON) src/check_phases.py
	$(PYTHON) src/check_resolutions.py
	$(PYTHON) src/check_four_block.py
	$(PYTHON) src/check_continuation.py
	$(PYTHON) src/check_run_agreements.py
	$(PYTHON) src/check_scatter.py
	$(MAKE) check-joint-selections
	$(MAKE) check-middle-trits
	$(MAKE) check-quotient-rectangles
	$(MAKE) check-entrance-pasts
	$(MAKE) check-sync-pasts
	$(MAKE) check-address-packing
	$(MAKE) check-address-population
	$(MAKE) check-intermediate
	$(MAKE) check-exceptional
	$(MAKE) check-parity-splits
	$(MAKE) check-sparse-siblings
	$(MAKE) check-translated-gaps
	$(MAKE) check-recurring-deficits
	$(PYTHON) src/check_conditional_h.py

$(BUILD):
	mkdir -p $@

$(BUILD)/%: src/%.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BUILD)/height_kernels: src/rank_count.hpp

$(BUILD)/rank_prefix $(BUILD)/address_moments $(BUILD)/lifted_ranks $(BUILD)/carry_pairs $(BUILD)/height_kernels $(BUILD)/occupancy_seed: src/ntt.hpp
$(BUILD)/trit_fourth $(BUILD)/strip_moments $(BUILD)/link_orbit: src/fixed_complex.hpp
$(BUILD)/link_orbit: CXXFLAGS += -pthread
$(BUILD)/link_sixth: src/link_orbit.cpp src/fixed_complex.hpp | $(BUILD)
	$(CXX) $(CXXFLAGS) -pthread -DLINK_SIXTH $< -o $@
$(BUILD)/overlap_counts: CXXFLAGS += -march=native

reproduce-overlap: $(BUILD)/rank_prefix $(BUILD)/overlap_counts
	$(PYTHON) src/weight_bounds.py > $(BUILD)/weight_bounds.csv
	cmp data/weight_bounds.csv $(BUILD)/weight_bounds.csv
	$(PYTHON) src/rank_profile.py --signed $(BUILD)/signed_profile.csv > $(BUILD)/rank_profile.csv
	head -n 55 data/rank_profile.csv | cmp - $(BUILD)/rank_profile.csv
	head -n 52 data/signed_profile.csv | cmp - $(BUILD)/signed_profile.csv
	$(BUILD)/overlap_counts 19 12 86 45 > $(BUILD)/overlap_19_12.csv
	cmp data/overlap_19_12.csv $(BUILD)/overlap_19_12.csv
	$(PYTHON) src/check_overlap.py --binaries

reproduce-profile: $(BUILD)/rank_prefix
	$(PYTHON) src/rank_profile.py --full --signed $(BUILD)/full_signed.csv > $(BUILD)/full_profile.csv
	cmp data/rank_profile.csv $(BUILD)/full_profile.csv
	cmp data/signed_profile.csv $(BUILD)/full_signed.csv

reproduce-intersections: $(BUILD)/large_intersections $(BUILD)/rank_prefix
	$(BUILD)/large_intersections 19 12 > $(BUILD)/large_intersections.csv
	cmp data/large_intersections_19_12.csv $(BUILD)/large_intersections.csv
	$(PYTHON) src/check_cancellation.py --binaries

reproduce-lift: $(BUILD)/lifted_ranks
	$(PYTHON) src/lifted_profile.py > $(BUILD)/lifted_profile.csv
	cmp data/lifted_profile.csv $(BUILD)/lifted_profile.csv
	$(PYTHON) src/check_lift.py --binaries

reproduce-endpoints: $(BUILD)/endpoint_arcs $(BUILD)/endpoint_collisions
	$(PYTHON) src/endpoint_arcs.py --arcs $(BUILD)/endpoint_arcs.csv > $(BUILD)/prefix_bounds.csv
	cmp data/prefix_bounds.csv $(BUILD)/prefix_bounds.csv
	cmp data/endpoint_arcs.csv $(BUILD)/endpoint_arcs.csv
	echo m,k,h,starts,X,occupancy,classes > $(BUILD)/endpoint_collisions.csv
	$(BUILD)/endpoint_collisions 19 12 18 >> $(BUILD)/endpoint_collisions.csv
	$(BUILD)/endpoint_collisions 30 19 28 >> $(BUILD)/endpoint_collisions.csv
	$(BUILD)/endpoint_collisions 38 24 36 >> $(BUILD)/endpoint_collisions.csv
	cmp data/endpoint_collisions.csv $(BUILD)/endpoint_collisions.csv
	$(PYTHON) src/check_endpoints.py --binaries

reproduce-ninth: $(BUILD)/entropy_fibers $(BUILD)/entropy_lifts
	echo m,k,cut,h,starts,X,carries,occupancy,classes > $(BUILD)/entropy_fibers.csv
	$(BUILD)/entropy_fibers 19 12 11 3 2 >> $(BUILD)/entropy_fibers.csv
	$(BUILD)/entropy_fibers 30 19 20 14 6 >> $(BUILD)/entropy_fibers.csv
	$(BUILD)/entropy_fibers 38 24 27 22 12 >> $(BUILD)/entropy_fibers.csv
	$(BUILD)/entropy_fibers 41 26 30 25 15 31 $(BUILD)/entropy_witnesses.csv >> $(BUILD)/entropy_fibers.csv
	cmp data/entropy_witnesses.csv $(BUILD)/entropy_witnesses.csv
	cmp data/entropy_fibers.csv $(BUILD)/entropy_fibers.csv
	echo m,k,cut,h,starts,carries,mask,classes > $(BUILD)/entropy_lifts.csv
	$(BUILD)/entropy_lifts 19 12 12 18 5 >> $(BUILD)/entropy_lifts.csv
	$(BUILD)/entropy_lifts 30 19 19 28 8 >> $(BUILD)/entropy_lifts.csv
	$(BUILD)/entropy_lifts 38 24 26 36 14 >> $(BUILD)/entropy_lifts.csv
	$(BUILD)/entropy_lifts 41 26 29 38 16 >> $(BUILD)/entropy_lifts.csv
	cmp data/entropy_lifts.csv $(BUILD)/entropy_lifts.csv
	$(PYTHON) src/separation.py > $(BUILD)/separation.csv
	cmp data/separation.csv $(BUILD)/separation.csv
	$(PYTHON) src/check_ninth.py --binaries

reproduce-sieve: $(BUILD)/entropy_sieve
	$(PYTHON) src/run_sieve.py > $(BUILD)/entropy_sieve.csv
	cmp data/entropy_sieve.csv $(BUILD)/entropy_sieve.csv
	$(PYTHON) src/check_sieve.py --binaries

$(BUILD)/strip_small: src/strip_moments.cpp src/fixed_complex.hpp | $(BUILD)
	$(CXX) $(CXXFLAGS) -DSTORED_LEVELS=4 $< -o $@

reproduce-filters: $(BUILD)/height_kernels $(BUILD)/recurring_scans
	$(PYTHON) src/anchor_filters.py $(BUILD)/anchor_prefixes.csv $(BUILD)/anchor_ratios.csv $(BUILD)/anchor_totals.csv
	cmp data/anchor_prefixes.csv $(BUILD)/anchor_prefixes.csv
	cmp data/anchor_ratios.csv $(BUILD)/anchor_ratios.csv
	cmp data/anchor_totals.csv $(BUILD)/anchor_totals.csv
	$(PYTHON) src/anchor_quotients.py > $(BUILD)/anchor_quotients.csv
	cmp data/anchor_quotients.csv $(BUILD)/anchor_quotients.csv
	$(PYTHON) src/anchor_moment.py > $(BUILD)/anchor_moment.csv
	cmp data/anchor_moment.csv $(BUILD)/anchor_moment.csv
	$(PYTHON) src/check_anchor_filters.py

reproduce-recurring: $(BUILD)/height_kernels $(BUILD)/recurring_scans $(BUILD)/descent_scan
	$(PYTHON) src/descent_scan.py > $(BUILD)/first_descent.csv
	cmp data/first_descent.csv $(BUILD)/first_descent.csv
	$(PYTHON) src/recurring_kernel.py > $(BUILD)/recurring_kernel.csv
	cmp data/recurring_kernel.csv $(BUILD)/recurring_kernel.csv
	$(PYTHON) src/recurring_scores.py > $(BUILD)/recurring_scores.csv
	cmp data/recurring_scores.csv $(BUILD)/recurring_scores.csv
	$(PYTHON) src/check_recurring.py --binaries

reproduce-bins: | $(BUILD)
	$(PYTHON) src/bin_pairs.py > $(BUILD)/bin_pairs.csv
	cmp data/bin_pairs.csv $(BUILD)/bin_pairs.csv
	$(PYTHON) src/check_bins.py

reproduce-scattered: | $(BUILD)
	$(PYTHON) src/scattered_bins.py > $(BUILD)/scattered_bins.csv
	cmp data/scattered_bins.csv $(BUILD)/scattered_bins.csv
	$(PYTHON) src/scattered_pairs.py > $(BUILD)/scattered_pairs.csv
	cmp data/scattered_pairs.csv $(BUILD)/scattered_pairs.csv
	$(PYTHON) src/check_scattered.py

reproduce-links: $(BUILD)/link_orbit $(BUILD)/link_sixth $(BUILD)/carry_pairs
	$(PYTHON) src/link_counts.py > $(BUILD)/link_counts.csv
	cmp data/link_counts.csv $(BUILD)/link_counts.csv
	$(PYTHON) src/link_ternary.py > $(BUILD)/link_ternary.csv
	cmp data/link_ternary.csv $(BUILD)/link_ternary.csv
	$(PYTHON) src/link_ternary.py --sixth > $(BUILD)/link_sixth.csv
	cmp data/link_sixth.csv $(BUILD)/link_sixth.csv
	$(PYTHON) src/check_links.py --binaries

reproduce-completions: $(BUILD)/height_kernels $(BUILD)/carry_pairs
	$(PYTHON) src/completion_cells.py > $(BUILD)/completion_cells.csv
	cmp data/completion_cells.csv $(BUILD)/completion_cells.csv
	$(PYTHON) src/completion_rank.py > $(BUILD)/completion_rank.csv
	cmp data/completion_rank.csv $(BUILD)/completion_rank.csv
	$(PYTHON) src/check_completions.py --binaries

reproduce-anchors: $(BUILD)/height_kernels $(BUILD)/history_arrays
	$(PYTHON) src/anchor_cells.py > $(BUILD)/anchor_cells.csv
	cmp data/anchor_cells.csv $(BUILD)/anchor_cells.csv
	$(PYTHON) src/anchor_arrays.py > $(BUILD)/anchor_arrays.csv
	cmp data/anchor_arrays.csv $(BUILD)/anchor_arrays.csv
	$(PYTHON) src/anchor_rank.py > $(BUILD)/anchor_rank.csv
	cmp data/anchor_rank.csv $(BUILD)/anchor_rank.csv
	$(PYTHON) src/check_anchor.py --binaries

reproduce-compatible: $(BUILD)/height_kernels
	$(PYTHON) src/compatible_paths.py > $(BUILD)/compatible_overlaps.csv
	cmp data/compatible_overlaps.csv $(BUILD)/compatible_overlaps.csv
	$(PYTHON) src/compatible_paths.py --grid > $(BUILD)/compatible_grid.csv
	cmp data/compatible_grid.csv $(BUILD)/compatible_grid.csv
	$(PYTHON) src/compatible_middle.py > $(BUILD)/compatible_middle.csv
	cmp data/compatible_middle.csv $(BUILD)/compatible_middle.csv
	$(PYTHON) src/compatible_kernel.py > $(BUILD)/compatible_kernel.csv
	cmp data/compatible_kernel.csv $(BUILD)/compatible_kernel.csv
	$(PYTHON) src/check_compatible.py --binaries

reproduce-balanced: $(BUILD)/history_arrays $(BUILD)/height_kernels
	$(PYTHON) src/balanced_arrays.py > $(BUILD)/balanced_arrays.csv
	cmp data/balanced_arrays.csv $(BUILD)/balanced_arrays.csv
	$(PYTHON) src/balanced_kernel.py > $(BUILD)/balanced_kernel.csv
	cmp data/balanced_kernel.csv $(BUILD)/balanced_kernel.csv
	$(PYTHON) src/balanced_model.py > $(BUILD)/balanced_model.csv
	cmp data/balanced_model.csv $(BUILD)/balanced_model.csv
	$(PYTHON) src/balanced_paths.py > $(BUILD)/balanced_paths.csv
	cmp data/balanced_paths.csv $(BUILD)/balanced_paths.csv
	$(PYTHON) src/forecast_tail.py > $(BUILD)/forecast_tail.csv
	cmp data/forecast_tail.csv $(BUILD)/forecast_tail.csv
	$(PYTHON) src/check_balanced.py --binaries

reproduce-histories: $(BUILD)/history_arrays $(BUILD)/height_kernels
	$(PYTHON) src/history_arrays.py > $(BUILD)/history_arrays.csv
	cmp data/history_arrays.csv $(BUILD)/history_arrays.csv
	$(PYTHON) src/history_kernel.py > $(BUILD)/history_kernel.csv
	cmp data/history_kernel.csv $(BUILD)/history_kernel.csv
	$(PYTHON) src/survivor_paths.py > $(BUILD)/survivor_paths.csv
	cmp data/survivor_paths.csv $(BUILD)/survivor_paths.csv
	$(PYTHON) src/check_history.py --binaries

reproduce-quotients: $(BUILD)/height_kernels
	$(PYTHON) src/quotient_populations.py > $(BUILD)/quotient_populations.csv
	cmp data/quotient_populations.csv $(BUILD)/quotient_populations.csv
	$(PYTHON) src/quotient_kernel.py > $(BUILD)/quotient_kernel.csv
	cmp data/quotient_kernel.csv $(BUILD)/quotient_kernel.csv
	$(PYTHON) src/check_quotients.py

reproduce-height: $(BUILD)/height_kernels
	$(PYTHON) src/joint_profiles.py > $(BUILD)/joint_profiles.csv
	cmp data/joint_profiles.csv $(BUILD)/joint_profiles.csv
	$(PYTHON) src/height_kernels.py > $(BUILD)/height_kernels.csv
	cmp data/height_kernels.csv $(BUILD)/height_kernels.csv
	$(PYTHON) src/height_pressure.py > $(BUILD)/height_pressure.csv
	cmp data/height_pressure.csv $(BUILD)/height_pressure.csv
	$(PYTHON) src/check_height.py --binaries

reproduce-lift-ranks: $(BUILD)/carry_pairs
	$(PYTHON) src/lift_cycles.py > $(BUILD)/lift_cycles.csv
	cmp data/lift_cycles.csv $(BUILD)/lift_cycles.csv
	$(PYTHON) src/shift_shells.py > $(BUILD)/shift_shells.csv
	cmp data/shift_shells.csv $(BUILD)/shift_shells.csv
	$(PYTHON) src/check_lift_ranks.py --binaries

reproduce-carries: $(BUILD)/carry_pairs $(BUILD)/strip_moments $(BUILD)/strip_small
	$(PYTHON) src/carry_pressure.py > $(BUILD)/carry_pressure.csv
	cmp data/carry_pressure.csv $(BUILD)/carry_pressure.csv
	$(PYTHON) src/terminal_arrays.py > $(BUILD)/terminal_arrays.csv
	cmp data/terminal_arrays.csv $(BUILD)/terminal_arrays.csv
	$(PYTHON) src/strip_certificate.py > $(BUILD)/strip_moments.csv
	cmp data/strip_moments.csv $(BUILD)/strip_moments.csv
	$(PYTHON) src/check_carries.py --binaries

reproduce-shared: $(BUILD)/trit_fourth
	$(PYTHON) src/trit_certificate.py > $(BUILD)/trit_fourth.csv
	cmp data/trit_fourth.csv $(BUILD)/trit_fourth.csv
	$(PYTHON) src/shared_digits.py > $(BUILD)/shared_digits.csv
	cmp data/shared_digits.csv $(BUILD)/shared_digits.csv
	$(PYTHON) src/centered.py > $(BUILD)/centered.csv
	cmp data/centered.csv $(BUILD)/centered.csv
	$(PYTHON) src/check_shared.py

reproduce-increments: | $(BUILD)
	$(PYTHON) src/primitive_moments.py > $(BUILD)/primitive_moments.csv
	cmp data/primitive_moments.csv $(BUILD)/primitive_moments.csv
	$(PYTHON) src/rotation_counts.py binary > $(BUILD)/rotation_counts.csv
	cmp data/rotation_counts.csv $(BUILD)/rotation_counts.csv
	$(PYTHON) src/rotation_counts.py ternary > $(BUILD)/ternary_rotations.csv
	cmp data/ternary_rotations.csv $(BUILD)/ternary_rotations.csv
	$(PYTHON) src/check_increments.py

reproduce-common: $(BUILD)/common_remainder $(BUILD)/remainder_moments
	$(PYTHON) src/remainder_profile.py branches > $(BUILD)/remainder_branches.csv
	cmp data/remainder_branches.csv $(BUILD)/remainder_branches.csv
	$(PYTHON) src/remainder_profile.py cuts > $(BUILD)/remainder_cuts.csv
	cmp data/remainder_cuts.csv $(BUILD)/remainder_cuts.csv
	$(PYTHON) src/check_common.py --binaries

reproduce-common-search: $(BUILD)/common_remainder
	$(PYTHON) src/run_common.py > $(BUILD)/common_search.csv
	cmp data/common_search.csv $(BUILD)/common_search.csv

reproduce: reproduce-overlap reproduce-profile reproduce-intersections reproduce-lift $(BUILD)/address_moments $(BUILD)/count_windows
	$(MAKE) reproduce-endpoints
	$(MAKE) reproduce-ninth reproduce-sieve
	$(MAKE) reproduce-common reproduce-common-search
	$(MAKE) reproduce-increments
	$(MAKE) reproduce-shared
	$(MAKE) reproduce-carries
	$(MAKE) reproduce-lift-ranks
	$(MAKE) reproduce-height
	$(MAKE) reproduce-quotients
	$(MAKE) reproduce-histories
	$(MAKE) reproduce-balanced
	$(MAKE) reproduce-compatible
	$(MAKE) reproduce-anchors
	$(MAKE) reproduce-completions
	$(MAKE) reproduce-links
	$(MAKE) reproduce-scattered
	$(MAKE) reproduce-bins
	$(MAKE) reproduce-recurring
	$(MAKE) reproduce-filters
	$(MAKE) reproduce-translation
	$(MAKE) reproduce-renewal-intervals
	$(MAKE) reproduce-window-fibers
	$(MAKE) reproduce-terminal-cores
	$(MAKE) reproduce-pair-transfer
	$(MAKE) reproduce-bin-returns
	$(MAKE) reproduce-grid-capacity
	$(MAKE) reproduce-seven-returns
	$(MAKE) reproduce-rectangle-pairs
	$(MAKE) reproduce-triple-forms
	$(MAKE) reproduce-family-frequency
	$(MAKE) reproduce-joint-support
	$(MAKE) reproduce-key-lists
	$(MAKE) reproduce-stable-bands
	$(MAKE) reproduce-cross-histories
	$(MAKE) reproduce-collision-energy
	$(MAKE) reproduce-recurrence
	$(MAKE) reproduce-stride
	$(MAKE) reproduce-divisor-lists
	$(MAKE) reproduce-parity-residence
	$(MAKE) reproduce-carry-windows
	$(MAKE) reproduce-odd-queues
	$(MAKE) reproduce-separated
	$(MAKE) reproduce-triple-carries
	$(MAKE) reproduce-matched-carries
	$(MAKE) reproduce-rank-trees
	$(MAKE) reproduce-tree-differences
	$(MAKE) reproduce-quotient-grids
	$(MAKE) reproduce-varying-partners
	$(MAKE) reproduce-global-compatibility
	$(MAKE) reproduce-reference-ratios
	$(MAKE) reproduce-aggregate-mass
	$(MAKE) reproduce-bin-occupancy
	$(MAKE) reproduce-island
	$(MAKE) reproduce-recovery
	$(MAKE) reproduce-average
	$(MAKE) reproduce-precision
	$(MAKE) reproduce-scales
	$(MAKE) reproduce-returns
	$(MAKE) reproduce-phases
	$(MAKE) reproduce-resolutions
	$(BUILD)/address_moments 22 > $(BUILD)/address_counts.csv
	$(BUILD)/count_windows 34 > $(BUILD)/window_counts.csv
	$(PYTHON) src/compare_data.py
	$(PYTHON) src/check_collatz.py

$(BUILD)/addresses.pdf: src/plot_addresses.py data/address_counts.csv | $(BUILD)
	$(PYTHON) src/plot_addresses.py

note: $(PDF) followup cancellation lift endpoints ninth common increments shared carries lift-ranks joint-product quotients histories forecasts compatible anchors completions links scattered bins recurring filters reading translation renewal-intervals window-fibers terminal-cores pair-transfer bin-returns grid-capacity seven-returns rectangle-pairs triple-forms family-frequency joint-support key-lists stable-bands cross-histories collision-energy recurrence stride divisor-lists parity-residence carry-windows odd-queues separated triple-carries matched-carries rank-trees tree-differences quotient-grids varying-partners global-compatibility reference-ratios aggregate-mass bin-occupancy island recovery suffix average precision scales solenoid returns phases resolutions synthesis four-block continuation run-agreements scatter continuation-summary conditional-h joint-selections middle-trits quotient-rectangles entrance-pasts sync-pasts address-packing address-population intermediate exceptional parity-splits sparse-siblings translated-gaps recurring-deficits

$(BUILD)/return_sieve: CXXFLAGS += -fopenmp

check-resolutions: $(BUILD)/resolution_scan
	$(PYTHON) src/check_resolutions.py --compiled

reproduce-resolutions: check-resolutions
	$(PYTHON) src/resolution_profiles.py > $(BUILD)/resolution_profiles.csv
	cmp data/resolution_profiles.csv $(BUILD)/resolution_profiles.csv
	$(PYTHON) src/resolution_cuts.py > $(BUILD)/resolution_cuts.csv
	cmp data/resolution_cuts.csv $(BUILD)/resolution_cuts.csv
	$(BUILD)/resolution_scan 28 20 $(BUILD)/resolution_late.csv > $(BUILD)/resolution_scan.csv
	cmp data/resolution_scan.csv $(BUILD)/resolution_scan.csv
	cmp data/resolution_late.csv $(BUILD)/resolution_late.csv

$(BUILD)/resolutions-figures.pdf: src/plot_resolutions.py src/resolution_profiles.py data/resolution_cuts.csv data/resolution_scan.csv | $(BUILD)
	$(PYTHON) src/plot_resolutions.py

resolutions: $(RESOLUTIONS)

$(RESOLUTIONS): note/resolutions.tex $(BUILD)/resolutions-figures.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/resolutions.pdf $@

check-phases: $(BUILD)/phase_lifts
	$(PYTHON) src/check_phases.py --compiled

reproduce-phases: check-phases
	$(BUILD)/phase_lifts > $(BUILD)/phase_lifts.csv
	cmp data/phase_lifts.csv $(BUILD)/phase_lifts.csv
	$(PYTHON) src/phase_targets.py > $(BUILD)/phase_targets.csv
	cmp data/phase_targets.csv $(BUILD)/phase_targets.csv

$(BUILD)/phases-figures.pdf: src/plot_phases.py data/phase_lifts.csv data/phase_targets.csv | $(BUILD)
	$(PYTHON) src/plot_phases.py

phases: $(PHASES)

$(PHASES): note/phases.tex $(BUILD)/phases-figures.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/phases.pdf $@

check-returns: $(BUILD)/return_sieve
	OMP_NUM_THREADS=2 $(PYTHON) src/check_returns.py --compiled

reproduce-returns: check-returns
	OMP_NUM_THREADS=2 $(BUILD)/return_sieve 43 32 > $(BUILD)/return_sieve.csv
	cmp data/return_sieve.csv $(BUILD)/return_sieve.csv

$(BUILD)/returns-figures.pdf: src/plot_returns.py data/return_sieve.csv | $(BUILD)
	$(PYTHON) src/plot_returns.py

returns: $(RETURNS)

$(RETURNS): note/returns.tex $(BUILD)/returns-figures.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/returns.pdf $@

check-solenoid:
	$(PYTHON) src/check_solenoid.py

$(BUILD)/solenoid-figures.pdf: src/plot_solenoid.py | $(BUILD)
	$(PYTHON) src/plot_solenoid.py

solenoid: $(SOLENOID)

$(SOLENOID): note/solenoid.tex $(BUILD)/solenoid-figures.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/solenoid.pdf $@

$(BUILD)/scale_scan: CXXFLAGS += -fopenmp

check-scales: $(BUILD)/scale_scan | $(BUILD)
	$(PYTHON) src/scales.py $(BUILD)
	cmp data/scale_lengths.csv $(BUILD)/scale_lengths.csv
	cmp data/scale_cover.csv $(BUILD)/scale_cover.csv
	OMP_NUM_THREADS=2 $(PYTHON) src/check_scales.py --compiled

reproduce-scales: check-scales
	OMP_NUM_THREADS=2 $(BUILD)/scale_scan 1099511627776 334 27 1 > $(BUILD)/scale_survivors.csv
	cmp data/scale_survivors.csv $(BUILD)/scale_survivors.csv
	OMP_NUM_THREADS=2 $(BUILD)/scale_scan 1099511627776 333 27 -1 > $(BUILD)/scale_opposite.csv
	cmp data/scale_opposite.csv $(BUILD)/scale_opposite.csv

cross-check-scales: $(BUILD)/scale_scan | $(BUILD)
	OMP_NUM_THREADS=2 $(BUILD)/scale_scan 1099511627776 334 28 1 > $(BUILD)/scale_second.csv
	cmp data/scale_survivors.csv $(BUILD)/scale_second.csv
	OMP_NUM_THREADS=2 $(BUILD)/scale_scan 1099511627776 333 28 -1 > $(BUILD)/scale_opposite_second.csv
	cmp data/scale_opposite.csv $(BUILD)/scale_opposite_second.csv

$(BUILD)/scales-figures.pdf: src/plot_scales.py data/scale_lengths.csv data/scale_cover.csv | $(BUILD)
	$(PYTHON) src/plot_scales.py

scales: $(SCALES)

$(SCALES): note/scales.tex $(BUILD)/scales-figures.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/scales.pdf $@

reproduce-precision: | $(BUILD)
	$(PYTHON) src/precision.py $(BUILD)
	cmp data/precision_pairs.csv $(BUILD)/precision_pairs.csv
	cmp data/precision_runs.csv $(BUILD)/precision_runs.csv
	$(PYTHON) src/check_precision.py

$(BUILD)/precision-figures.pdf: src/plot_precision.py data/precision_pairs.csv data/precision_runs.csv | $(BUILD)
	$(PYTHON) src/plot_precision.py

precision: $(PRECISION)

$(PRECISION): note/precision.tex $(BUILD)/precision-figures.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/precision.pdf $@

reproduce-average: reproduce-suffix
	$(PYTHON) src/average.py $(BUILD)
	cmp data/average_origins.csv $(BUILD)/average_origins.csv
	cmp data/average_windows.csv $(BUILD)/average_windows.csv
	$(PYTHON) src/check_average.py

cross-check-average: cross-check-suffix
	echo origin > $(BUILD)/average_origins_second.csv
	tail -n +2 $(BUILD)/survivors_second.csv | cut -d, -f1 | LC_ALL=C sort -n >> $(BUILD)/average_origins_second.csv
	cmp data/average_origins.csv $(BUILD)/average_origins_second.csv

$(BUILD)/average-figures.pdf: src/plot_average.py data/average_windows.csv | $(BUILD)
	$(PYTHON) src/plot_average.py

average: $(AVERAGE)

$(AVERAGE): note/average.tex $(BUILD)/average-figures.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/average.pdf $@

reproduce-suffix: $(BUILD)/suffix_scan | $(BUILD)
	$(BUILD)/suffix_scan 100000000000 27 $(BUILD)/survivors.csv > $(BUILD)/suffix_scan.csv
	cmp data/suffix_scan.csv $(BUILD)/suffix_scan.csv
	$(PYTHON) src/suffix_cells.py $(BUILD)
	cmp data/suffix_cells.csv $(BUILD)/suffix_cells.csv
	$(PYTHON) src/check_suffix.py --compiled

cross-check-suffix: $(BUILD)/suffix_scan | $(BUILD)
	$(BUILD)/suffix_scan 100000000000 29 $(BUILD)/survivors_second.csv > $(BUILD)/suffix_scan_second.csv
	cmp data/suffix_scan.csv $(BUILD)/suffix_scan_second.csv

$(BUILD)/suffix-figures.pdf: src/plot_suffix.py data/suffix_scan.csv data/suffix_cells.csv | $(BUILD)
	$(PYTHON) src/plot_suffix.py

suffix: $(SUFFIX)

$(SUFFIX): note/suffix.tex $(BUILD)/suffix-figures.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/suffix.pdf $@

reproduce-recovery: | $(BUILD)
	$(PYTHON) src/recovery.py $(BUILD)
	cmp data/recovery.csv $(BUILD)/recovery.csv
	cmp data/recovery_covers.csv $(BUILD)/recovery_covers.csv
	cmp data/recovery_witnesses.csv $(BUILD)/recovery_witnesses.csv
	$(PYTHON) src/check_recovery.py

$(BUILD)/recovery-figures.pdf: src/plot_recovery.py src/island.py data/recovery_witnesses.csv data/recovery_covers.csv | $(BUILD)
	$(PYTHON) src/plot_recovery.py

recovery: $(RECOVERY)

$(RECOVERY): note/recovery.tex $(BUILD)/recovery-figures.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/recovery.pdf $@

$(BUILD)/island_scan: CXXFLAGS += -fopenmp

$(BUILD)/island_second: src/island_scan.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) -fopenmp -DISLAND_JUMP=14 $< -o $@

reproduce-island: $(BUILD)/island_scan | $(BUILD)
	OMP_NUM_THREADS=2 $(BUILD)/island_scan 100000000000 26 729 30 > $(BUILD)/island_endpoints.csv
	cmp data/island_endpoints.csv $(BUILD)/island_endpoints.csv
	$(PYTHON) src/island.py $(BUILD)
	cmp data/island_starts.csv $(BUILD)/island_starts.csv
	cmp data/island_cells.csv $(BUILD)/island_cells.csv
	cmp data/island_scales.csv $(BUILD)/island_scales.csv
	OMP_NUM_THREADS=2 $(PYTHON) src/check_island.py --compiled

cross-check-island: $(BUILD)/island_second | $(BUILD)
	OMP_NUM_THREADS=2 $(BUILD)/island_second 100000000000 25 729 29 > $(BUILD)/island_second.csv
	$(PYTHON) src/check_island.py --second

$(BUILD)/island-figures.pdf: src/plot_island.py src/island.py data/island_starts.csv data/island_scales.csv data/island_cells.csv | $(BUILD)
	$(PYTHON) src/plot_island.py

island: $(ISLAND)

$(ISLAND): note/island.tex $(BUILD)/island-figures.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/island.pdf $@

reproduce-bin-occupancy: $(BUILD)/bin_occupancy $(BUILD)/occupancy_seed | $(BUILD)
	$(PYTHON) src/run_bin_occupancy.py > $(BUILD)/bin_occupancy.csv
	cmp data/bin_occupancy.csv $(BUILD)/bin_occupancy.csv
	$(PYTHON) src/check_bin_occupancy.py --compiled
	$(PYTHON) src/occupancy_seed.py > $(BUILD)/occupancy_seed.csv
	cmp data/occupancy_seed.csv $(BUILD)/occupancy_seed.csv
	$(PYTHON) src/check_occupancy_seed.py --compiled

bin-occupancy: $(BIN_OCCUPANCY)

$(BIN_OCCUPANCY): note/bin-occupancy.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/bin-occupancy.pdf $@

reproduce-aggregate-mass: | $(BUILD)
	$(PYTHON) src/aggregate_mass.py > $(BUILD)/aggregate_mass.csv
	cmp data/aggregate_mass.csv $(BUILD)/aggregate_mass.csv
	$(PYTHON) src/check_aggregate_mass.py
	$(PYTHON) src/check_aggregate_depth.py

$(BUILD)/mass-profiles.pdf: src/plot_aggregate_mass.py data/aggregate_mass.csv | $(BUILD)
	$(PYTHON) src/plot_aggregate_mass.py

aggregate-mass: $(AGGREGATE_MASS)

$(AGGREGATE_MASS): note/aggregate-mass.tex $(BUILD)/mass-profiles.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/aggregate-mass.pdf $@

reproduce-reference-ratios: | $(BUILD)
	$(PYTHON) src/reference_ratios.py > $(BUILD)/reference_ratios.csv
	cmp data/reference_ratios.csv $(BUILD)/reference_ratios.csv
	$(PYTHON) src/check_reference_ratios.py
	$(PYTHON) src/check_reference_addresses.py

reference-ratios: $(REFERENCE_RATIOS)

$(REFERENCE_RATIOS): note/reference-ratios.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/reference-ratios.pdf $@

reproduce-global-compatibility: | $(BUILD)
	$(PYTHON) src/quotient_deficit.py > $(BUILD)/quotient_deficit.csv
	cmp data/quotient_deficit.csv $(BUILD)/quotient_deficit.csv
	$(PYTHON) src/quotient_precision.py > $(BUILD)/quotient_precision.csv
	cmp data/quotient_precision.csv $(BUILD)/quotient_precision.csv
	$(PYTHON) src/check_quotient_precision.py
	$(PYTHON) src/quotient_compatibility.py > $(BUILD)/quotient_compatibility.csv
	cmp data/quotient_compatibility.csv $(BUILD)/quotient_compatibility.csv
	$(PYTHON) src/check_quotient_compatibility.py

global-compatibility: $(GLOBAL_COMPATIBILITY)

$(GLOBAL_COMPATIBILITY): note/global-compatibility.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/global-compatibility.pdf $@

reproduce-varying-partners: | $(BUILD)
	$(PYTHON) src/partner_witness.py > $(BUILD)/partner_witness.csv
	cmp data/partner_witness.csv $(BUILD)/partner_witness.csv
	$(PYTHON) src/varying_partners.py > $(BUILD)/varying_partners.csv
	cmp data/varying_partners.csv $(BUILD)/varying_partners.csv
	$(PYTHON) src/check_varying_partners.py
	$(PYTHON) src/check_partner_witness.py
	$(PYTHON) src/check_partner_construction.py

varying-partners: $(VARYING_PARTNERS)

$(VARYING_PARTNERS): note/varying-partners.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/varying-partners.pdf $@

reproduce-quotient-grids: | $(BUILD)
	$(PYTHON) src/quotient_grids.py > $(BUILD)/quotient_grids.csv
	cmp data/quotient_grids.csv $(BUILD)/quotient_grids.csv
	$(PYTHON) src/quotient_faces.py > $(BUILD)/quotient_faces.csv
	cmp data/quotient_faces.csv $(BUILD)/quotient_faces.csv
	$(PYTHON) src/check_quotient_grids.py
	$(PYTHON) src/check_quotient_faces.py

quotient-grids: $(QUOTIENT_GRIDS)

$(QUOTIENT_GRIDS): note/quotient-grids.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/quotient-grids.pdf $@

reproduce-tree-differences: | $(BUILD)
	$(PYTHON) src/tree_differences.py > $(BUILD)/tree_differences.csv
	cmp data/tree_differences.csv $(BUILD)/tree_differences.csv
	$(PYTHON) src/check_tree_differences.py
	$(PYTHON) src/relaxed_tails.py

tree-differences: $(TREE_DIFFERENCES)

$(TREE_DIFFERENCES): note/tree-differences.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/tree-differences.pdf $@

reproduce-rank-trees: | $(BUILD)
	$(PYTHON) src/rank_trees.py > $(BUILD)/rank_trees.csv
	cmp data/rank_trees.csv $(BUILD)/rank_trees.csv
	$(PYTHON) src/check_rank_trees.py

rank-trees: $(RANK_TREES)

$(RANK_TREES): note/rank-trees.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/rank-trees.pdf $@

reproduce-matched-carries: | $(BUILD)
	$(PYTHON) src/search_matched_carries.py
	$(PYTHON) src/matched_carries.py > $(BUILD)/matched_carries.csv
	cmp data/matched_carries.csv $(BUILD)/matched_carries.csv
	$(PYTHON) src/matching_depth.py
	$(PYTHON) src/check_matched_carries.py

matched-carries: $(MATCHED_CARRIES)

$(MATCHED_CARRIES): note/matched-carries.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/matched-carries.pdf $@

reproduce-triple-carries: | $(BUILD)
	$(PYTHON) src/search_triple_carries.py
	$(PYTHON) src/triple_carries.py forks > $(BUILD)/triple_forks.csv
	$(PYTHON) src/triple_carries.py weights > $(BUILD)/triple_weights.csv
	cmp data/triple_forks.csv $(BUILD)/triple_forks.csv
	cmp data/triple_weights.csv $(BUILD)/triple_weights.csv
	$(PYTHON) src/check_triple_carries.py

triple-carries: $(TRIPLE_CARRIES)

$(TRIPLE_CARRIES): note/triple-carries.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/triple-carries.pdf $@

reproduce-separated: $(BUILD)/separated_census | $(BUILD)
	$(PYTHON) src/separated.py > $(BUILD)/separated_keys.csv
	$(PYTHON) src/separated.py --parameters > $(BUILD)/separated_parameters.txt
	cmp data/separated_keys.csv $(BUILD)/separated_keys.csv
	$(BUILD)/separated_census forward $(BUILD)/separated_census.csv $(BUILD)/separated_offsets.csv < $(BUILD)/separated_parameters.txt
	cmp data/separated_census.csv $(BUILD)/separated_census.csv
	cmp data/separated_offsets.csv $(BUILD)/separated_offsets.csv
	$(BUILD)/separated_census backward $(BUILD)/backward_census.csv $(BUILD)/backward_offsets.csv < $(BUILD)/separated_parameters.txt
	cmp data/separated_census.csv $(BUILD)/backward_census.csv
	cmp data/separated_offsets.csv $(BUILD)/backward_offsets.csv
	$(PYTHON) src/check_separated.py

separated: $(SEPARATED)

$(SEPARATED): note/separated.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/separated.pdf $@

reproduce-odd-queues: | $(BUILD)
	$(PYTHON) src/odd_queues.py $(BUILD)/odd_queues.csv $(BUILD)/carry_laws.csv $(BUILD)/carry_triples.csv
	cmp data/odd_queues.csv $(BUILD)/odd_queues.csv
	cmp data/carry_laws.csv $(BUILD)/carry_laws.csv
	cmp data/carry_triples.csv $(BUILD)/carry_triples.csv
	$(PYTHON) src/check_odd_queues.py

odd-queues: $(ODD_QUEUES)

$(ODD_QUEUES): note/odd-queues.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/odd-queues.pdf $@

reproduce-carry-windows: | $(BUILD)
	$(PYTHON) src/carry_windows.py $(BUILD)/carry_windows.csv $(BUILD)/carry_steps.csv
	$(PYTHON) src/carry_gadgets.py > $(BUILD)/carry_gadgets.csv
	cmp data/carry_windows.csv $(BUILD)/carry_windows.csv
	cmp data/carry_steps.csv $(BUILD)/carry_steps.csv
	cmp data/carry_gadgets.csv $(BUILD)/carry_gadgets.csv
	$(PYTHON) src/check_carry_windows.py

carry-windows: $(CARRY_WINDOWS)

$(CARRY_WINDOWS): note/carry-windows.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/carry-windows.pdf $@

reproduce-parity-residence: | $(BUILD)
	$(PYTHON) src/parity_residence.py > $(BUILD)/parity_residence.csv
	cmp data/parity_residence.csv $(BUILD)/parity_residence.csv
	$(PYTHON) src/terminal_proximity.py > $(BUILD)/terminal_proximity.csv
	cmp data/terminal_proximity.csv $(BUILD)/terminal_proximity.csv
	$(PYTHON) src/ternary_increments.py > $(BUILD)/ternary_increments.csv
	cmp data/ternary_increments.csv $(BUILD)/ternary_increments.csv
	$(PYTHON) src/check_parity_residence.py

parity-residence: $(PARITY_RESIDENCE)

$(BUILD)/terminal-proximity.pdf: src/plot_terminal_proximity.py data/terminal_proximity.csv | $(BUILD)
	$(PYTHON) src/plot_terminal_proximity.py $@

$(PARITY_RESIDENCE): note/parity-residence.tex $(BUILD)/terminal-proximity.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/parity-residence.pdf $@

reproduce-divisor-lists: | $(BUILD)
	$(PYTHON) src/divisor_rates.py > $(BUILD)/divisor_rates.csv
	cmp data/divisor_rates.csv $(BUILD)/divisor_rates.csv
	$(PYTHON) src/divisor_lists.py > $(BUILD)/divisor_lists.csv
	cmp data/divisor_lists.csv $(BUILD)/divisor_lists.csv
	$(PYTHON) src/check_divisor_lists.py

divisor-lists: $(DIVISORS)

$(DIVISORS): note/divisor-lists.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/divisor-lists.pdf $@

reproduce-stride: | $(BUILD)
	$(PYTHON) src/stride.py > $(BUILD)/stride.csv
	cmp data/stride.csv $(BUILD)/stride.csv
	$(PYTHON) src/check_stride.py

stride: $(STRIDE)

$(STRIDE): note/stride.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/stride.pdf $@

reproduce-recurrence: | $(BUILD)
	$(PYTHON) src/recurrence.py > $(BUILD)/recurrence.csv
	cmp data/recurrence.csv $(BUILD)/recurrence.csv
	$(PYTHON) src/check_recurrence.py

recurrence: $(RECURRENCE)

$(RECURRENCE): note/recurrence.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/recurrence.pdf $@

reproduce-collision-energy: $(BUILD)/height_kernels | $(BUILD)
	$(PYTHON) src/collision_moments.py > $(BUILD)/collision_moments.csv
	cmp data/collision_moments.csv $(BUILD)/collision_moments.csv
	$(PYTHON) src/collision_arrays.py > $(BUILD)/collision_arrays.csv
	cmp data/collision_arrays.csv $(BUILD)/collision_arrays.csv
	$(PYTHON) src/check_collision_energy.py

collision-energy: $(COLLISION_ENERGY)

$(COLLISION_ENERGY): note/collision-energy.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/collision-energy.pdf $@

reproduce-cross-histories: $(BUILD)/height_kernels | $(BUILD)
	$(PYTHON) src/cross_moments.py > $(BUILD)/cross_moments.csv
	cmp data/cross_moments.csv $(BUILD)/cross_moments.csv
	$(PYTHON) src/cross_histories.py > $(BUILD)/cross_histories.csv
	cmp data/cross_histories.csv $(BUILD)/cross_histories.csv
	$(PYTHON) src/check_cross_histories.py

cross-histories: $(CROSS_HISTORIES)

$(CROSS_HISTORIES): note/cross-histories.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/cross-histories.pdf $@

reproduce-stable-bands: $(BUILD)/height_kernels | $(BUILD)
	$(PYTHON) src/band_moments.py > $(BUILD)/band_moments.csv
	cmp data/band_moments.csv $(BUILD)/band_moments.csv
	$(PYTHON) src/stable_bands.py > $(BUILD)/stable_bands.csv
	cmp data/stable_bands.csv $(BUILD)/stable_bands.csv
	$(PYTHON) src/check_stable_bands.py

stable-bands: $(STABLE_BANDS)

$(STABLE_BANDS): note/stable-bands.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/stable-bands.pdf $@

reproduce-key-lists: | $(BUILD)
	$(PYTHON) src/key_lists.py > $(BUILD)/key_lists.csv
	cmp data/key_lists.csv $(BUILD)/key_lists.csv
	$(PYTHON) src/key_lists.py --grids > $(BUILD)/key_grids.csv
	cmp data/key_grids.csv $(BUILD)/key_grids.csv
	$(PYTHON) src/check_key_lists.py

key-lists: $(KEY_LISTS)

$(KEY_LISTS): note/key-lists.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/key-lists.pdf $@

reproduce-joint-support: | $(BUILD)
	$(PYTHON) src/joint_support.py > $(BUILD)/joint_support.csv
	cmp data/joint_support.csv $(BUILD)/joint_support.csv
	$(PYTHON) src/check_joint_support.py

joint-support: $(JOINT_SUPPORT)

$(JOINT_SUPPORT): note/joint-support.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/joint-support.pdf $@

reproduce-family-frequency: | $(BUILD)
	$(PYTHON) src/family_frequency.py > $(BUILD)/family_frequency.csv
	cmp data/family_frequency.csv $(BUILD)/family_frequency.csv
	$(PYTHON) src/check_family_frequency.py

family-frequency: $(FAMILY_FREQUENCY)

$(FAMILY_FREQUENCY): note/family-frequency.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/family-frequency.pdf $@

reproduce-triple-forms: $(BUILD)/height_kernels | $(BUILD)
	$(PYTHON) src/triple_forms.py > $(BUILD)/triple_forms.csv
	cmp data/triple_forms.csv $(BUILD)/triple_forms.csv
	$(PYTHON) src/form_rank.py > $(BUILD)/form_rank.csv
	cmp data/form_rank.csv $(BUILD)/form_rank.csv
	$(PYTHON) src/check_triple_forms.py --kernels

$(BUILD)/forms-plot.pdf: src/plot_triple_forms.py data/triple_forms.csv | $(BUILD)
	$(PYTHON) src/plot_triple_forms.py

triple-forms: $(TRIPLE_FORMS)

$(TRIPLE_FORMS): note/triple-forms.tex $(BUILD)/forms-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/triple-forms.pdf $@

reproduce-rectangle-pairs: $(BUILD)/height_kernels $(BUILD)/carry_pairs | $(BUILD)
	$(PYTHON) src/rectangle_pairs.py > $(BUILD)/rectangle_pairs.csv
	cmp data/rectangle_pairs.csv $(BUILD)/rectangle_pairs.csv
	$(PYTHON) src/rectangle_rank.py seed > $(BUILD)/rectangle_seed.csv
	cmp data/rectangle_seed.csv $(BUILD)/rectangle_seed.csv
	$(PYTHON) src/rectangle_rank.py > $(BUILD)/rectangle_rank.csv
	cmp data/rectangle_rank.csv $(BUILD)/rectangle_rank.csv
	$(PYTHON) src/check_rectangle_pairs.py

$(BUILD)/rectangle-plot.pdf: src/plot_rectangle_pairs.py data/rectangle_pairs.csv | $(BUILD)
	$(PYTHON) src/plot_rectangle_pairs.py

rectangle-pairs: $(RECTANGLE_PAIRS)

$(RECTANGLE_PAIRS): note/rectangle-pairs.tex $(BUILD)/rectangle-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/rectangle-pairs.pdf $@

reproduce-seven-returns: $(BUILD)/height_kernels $(BUILD)/carry_pairs | $(BUILD)
	$(PYTHON) src/seven_returns.py > $(BUILD)/seven_returns.csv
	cmp data/seven_returns.csv $(BUILD)/seven_returns.csv
	$(PYTHON) src/six_returns.py > $(BUILD)/six_returns.csv
	cmp data/six_returns.csv $(BUILD)/six_returns.csv
	$(PYTHON) src/seven_rank.py seed > $(BUILD)/seven_seed.csv
	cmp data/seven_seed.csv $(BUILD)/seven_seed.csv
	$(PYTHON) src/seven_rank.py > $(BUILD)/seven_rank.csv
	cmp data/seven_rank.csv $(BUILD)/seven_rank.csv
	$(PYTHON) src/check_seven_returns.py

$(BUILD)/seven-plot.pdf: src/plot_seven_returns.py data/seven_returns.csv data/six_returns.csv | $(BUILD)
	$(PYTHON) src/plot_seven_returns.py

seven-returns: $(SEVEN_RETURNS)

$(SEVEN_RETURNS): note/seven-returns.tex $(BUILD)/seven-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/seven-returns.pdf $@

reproduce-grid-capacity: | $(BUILD)
	$(PYTHON) src/grid_capacity.py > $(BUILD)/grid_capacity.csv
	cmp data/grid_capacity.csv $(BUILD)/grid_capacity.csv
	$(PYTHON) src/check_grid_capacity.py

$(BUILD)/grid-plot.pdf: src/plot_grid_capacity.py data/grid_capacity.csv | $(BUILD)
	$(PYTHON) src/plot_grid_capacity.py

grid-capacity: $(GRID_CAPACITY)

$(GRID_CAPACITY): note/grid-capacity.tex $(BUILD)/grid-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/grid-capacity.pdf $@

reproduce-bin-returns: | $(BUILD)
	$(PYTHON) src/bin_returns.py > $(BUILD)/bin_returns.csv
	cmp data/bin_returns.csv $(BUILD)/bin_returns.csv
	$(PYTHON) src/return_grids.py > $(BUILD)/return_grids.csv
	cmp data/return_grids.csv $(BUILD)/return_grids.csv
	$(PYTHON) src/check_bin_returns.py

$(BUILD)/return-plots.pdf: src/plot_bin_returns.py data/bin_returns.csv | $(BUILD)
	$(PYTHON) src/plot_bin_returns.py

bin-returns: $(BIN_RETURNS)

$(BIN_RETURNS): note/bin-returns.tex $(BUILD)/return-plots.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/bin-returns.pdf $@

reproduce-pair-transfer: $(BUILD)/height_kernels $(BUILD)/carry_pairs | $(BUILD)
	$(PYTHON) src/transfer_moments.py > $(BUILD)/transfer_moments.csv
	cmp data/transfer_moments.csv $(BUILD)/transfer_moments.csv
	$(PYTHON) src/pair_transfer.py > $(BUILD)/pair_transfer.csv
	cmp data/pair_transfer.csv $(BUILD)/pair_transfer.csv
	$(PYTHON) src/check_pair_transfer.py --binary

$(BUILD)/transfer-plots.pdf: src/plot_pair_transfer.py data/pair_transfer.csv | $(BUILD)
	$(PYTHON) src/plot_pair_transfer.py

pair-transfer: $(PAIR_TRANSFER)

$(PAIR_TRANSFER): note/pair-transfer.tex $(BUILD)/transfer-plots.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/pair-transfer.pdf $@

reproduce-terminal-cores: | $(BUILD)
	$(PYTHON) src/terminal_cores.py > $(BUILD)/terminal_cores.csv
	cmp data/terminal_cores.csv $(BUILD)/terminal_cores.csv
	$(PYTHON) src/check_terminal_cores.py

$(BUILD)/terminal-plot.pdf: src/plot_terminal_cores.py src/terminal_cores.py data/terminal_cores.csv | $(BUILD)
	$(PYTHON) src/plot_terminal_cores.py

terminal-cores: $(TERMINAL_CORES)

$(TERMINAL_CORES): note/terminal-cores.tex $(BUILD)/terminal-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/terminal-cores.pdf $@

reproduce-window-fibers: | $(BUILD)
	$(PYTHON) src/window_fibers.py > $(BUILD)/window_fibers.csv
	cmp data/window_fibers.csv $(BUILD)/window_fibers.csv
	$(PYTHON) src/check_window_fibers.py

window-fibers: $(WINDOW_FIBERS)

$(WINDOW_FIBERS): note/window-fibers.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/window-fibers.pdf $@

reproduce-renewal-intervals: | $(BUILD)
	$(PYTHON) src/renewal_intervals.py > $(BUILD)/renewal_intervals.csv
	cmp data/renewal_intervals.csv $(BUILD)/renewal_intervals.csv
	$(PYTHON) src/check_renewal_intervals.py

renewal-intervals: $(RENEWAL_INTERVALS)

$(RENEWAL_INTERVALS): note/renewal-intervals.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/renewal-intervals.pdf $@

reproduce-translation: | $(BUILD)
	$(PYTHON) src/translation_stats.py > $(BUILD)/translation_stats.csv
	cmp data/translation_stats.csv $(BUILD)/translation_stats.csv
	$(PYTHON) src/check_translation.py

translation: $(TRANSLATION)

$(TRANSLATION): note/translation-entropy.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/translation-entropy.pdf $@

reading: $(READING)

$(READING): note/reading-equation-14.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/reading-equation-14.pdf $@

filters: $(FILTERS)

$(BUILD)/filter-plot.pdf: src/plot_filters.py data/anchor_ratios.csv data/anchor_totals.csv | $(BUILD)
	$(PYTHON) src/plot_filters.py

$(FILTERS): note/anchor-probabilities.tex $(BUILD)/filter-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/anchor-probabilities.pdf $@

recurring: $(RECURRING)

$(BUILD)/recurring-plot.pdf: src/plot_recurring.py data/recurring_scores.csv | $(BUILD)
	$(PYTHON) src/plot_recurring.py

$(RECURRING): note/recurring-differences.tex $(BUILD)/recurring-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/recurring-differences.pdf $@

bins: $(BINS)

$(BUILD)/bin-plot.pdf: src/plot_bins.py src/bin_orders.py | $(BUILD)
	$(PYTHON) src/plot_bins.py

$(BINS): note/bin-populations.tex $(BUILD)/bin-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/bin-populations.pdf $@

scattered: $(SCATTERED)

$(BUILD)/scatter-plot.pdf: src/plot_scattered.py src/scattered_bins.py | $(BUILD)
	$(PYTHON) src/plot_scattered.py

$(SCATTERED): note/scattered-bins.tex $(BUILD)/scatter-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/scattered-bins.pdf $@

links: $(LINKS)

$(BUILD)/link-plot.pdf: src/plot_links.py src/link_counts.py | $(BUILD)
	$(PYTHON) src/plot_links.py

$(LINKS): note/link-windows.tex $(BUILD)/link-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/link-windows.pdf $@

completions: $(COMPLETIONS)

$(BUILD)/completion-plot.pdf: src/plot_completions.py data/completion_cells.csv | $(BUILD)
	$(PYTHON) src/plot_completions.py

$(COMPLETIONS): note/fixed-completions.tex $(BUILD)/completion-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/fixed-completions.pdf $@

anchors: $(ANCHORS)

$(BUILD)/anchor-plot.pdf: src/plot_anchor.py src/anchor_votes.py | $(BUILD)
	$(PYTHON) src/plot_anchor.py

$(ANCHORS): note/anchor-translations.tex $(BUILD)/anchor-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/anchor-translations.pdf $@

compatible: $(COMPATIBLE)

$(BUILD)/compatible-plot.pdf: src/plot_compatible.py data/compatible_grid.csv | $(BUILD)
	$(PYTHON) src/plot_compatible.py

$(COMPATIBLE): note/compatible-suffixes.tex $(BUILD)/compatible-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/compatible-suffixes.pdf $@

forecasts: $(FORECASTS)

$(BUILD)/forecast-plot.pdf: src/plot_forecasts.py data/balanced_paths.csv | $(BUILD)
	$(PYTHON) src/plot_forecasts.py

$(FORECASTS): note/quotient-forecasts.tex $(BUILD)/forecast-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/quotient-forecasts.pdf $@

histories: $(HISTORIES)

$(BUILD)/survivors-plot.pdf: src/plot_survivors.py | $(BUILD)
	$(PYTHON) src/plot_survivors.py

$(HISTORIES): note/surviving-lifts.tex $(BUILD)/survivors-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/surviving-lifts.pdf $@

quotients: $(QUOTIENTS)

$(BUILD)/quotient-plot.pdf: src/plot_quotients.py | $(BUILD)
	$(PYTHON) src/plot_quotients.py

$(QUOTIENTS): note/quotient-populations.tex $(BUILD)/quotient-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/quotient-populations.pdf $@

joint-product: $(JOINT_PRODUCT)

$(BUILD)/height-plot.pdf: src/plot_height.py | $(BUILD)
	$(PYTHON) src/plot_height.py

$(JOINT_PRODUCT): note/joint-product.tex $(BUILD)/height-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/joint-product.pdf $@

lift-ranks: $(LIFT_RANKS)

$(BUILD)/cycle-plot.pdf: src/plot_lift_ranks.py data/lift_cycles.csv | $(BUILD)
	$(PYTHON) src/plot_lift_ranks.py

$(LIFT_RANKS): note/lift-ranks.tex $(BUILD)/cycle-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/lift-ranks.pdf $@

carries: $(CARRIES)

$(BUILD)/carry-plot.pdf: src/plot_carries.py data/terminal_arrays.csv | $(BUILD)
	$(PYTHON) src/plot_carries.py

$(CARRIES): note/carry-signs.tex $(BUILD)/carry-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/carry-signs.pdf $@

shared: $(SHARED)

$(BUILD)/shared-plot.pdf: src/plot_shared.py data/centered.csv | $(BUILD)
	$(PYTHON) src/plot_shared.py

$(SHARED): note/shared-digits.tex $(BUILD)/shared-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/shared-digits.pdf $@

increments: $(INCREMENTS)

$(BUILD)/increments-plot.pdf: src/plot_increments.py data/primitive_moments.csv | $(BUILD)
	$(PYTHON) src/plot_increments.py

$(INCREMENTS): note/joint-increments.tex $(BUILD)/increments-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/joint-increments.pdf $@

common: $(COMMON)

$(BUILD)/common-plot.pdf: src/plot_common.py data/remainder_branches.csv | $(BUILD)
	$(PYTHON) src/plot_common.py

$(COMMON): note/common-remainder.tex $(BUILD)/common-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/common-remainder.pdf $@

ninth: $(NINTH)

$(BUILD)/ninth-plot.pdf: src/plot_ninth.py data/entropy_fibers.csv | $(BUILD)
	$(PYTHON) src/plot_ninth.py

$(NINTH): note/ninth-moment.tex $(BUILD)/ninth-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/ninth-moment.pdf $@

endpoints: $(ENDPOINTS)

$(BUILD)/endpoint-plot.pdf: src/plot_endpoints.py data/prefix_bounds.csv | $(BUILD)
	$(PYTHON) src/plot_endpoints.py

$(ENDPOINTS): note/endpoint-collisions.tex $(BUILD)/endpoint-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/endpoint-collisions.pdf $@

lift: $(LIFT)

$(BUILD)/lift-plot.pdf: src/plot_lift.py data/lifted_profile.csv | $(BUILD)
	$(PYTHON) src/plot_lift.py

$(LIFT): note/lifted-cancellation.tex $(BUILD)/lift-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/lifted-cancellation.pdf $@

cancellation: $(CANCELLATION)

$(BUILD)/cancellation-plot.pdf: src/plot_cancellation.py data/signed_profile.csv | $(BUILD)
	$(PYTHON) src/plot_cancellation.py

$(CANCELLATION): note/cancellation.tex $(BUILD)/cancellation-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/cancellation.pdf $@

followup: $(FOLLOWUP)

$(FOLLOWUP): note/shift-overlap.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/shift-overlap.pdf $@

$(PDF): note/atg-collatz.tex $(BUILD)/addresses.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/atg-collatz.pdf $@

.PHONY: synthesis check-synthesis
synthesis: output/pdf/synthesis.pdf

check-synthesis: synthesis
	$(PYTHON) src/check_synthesis.py

$(BUILD)/synthesis-art.pdf: src/plot_synthesis.py data/address_counts.csv data/recurring_scores.csv data/island_cells.csv data/island_scales.csv data/resolution_scan.csv | $(BUILD)
	$(PYTHON) src/plot_synthesis.py

output/pdf/synthesis.pdf: note/synthesis.tex note/synthesis-guide.tex $(BUILD)/synthesis-art.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/synthesis.pdf $@

.PHONY: four-block check-four-block reproduce-four-block replay-four-block-ternary
four-block: output/pdf/four-block.pdf

check-four-block: $(BUILD)/four_block
	$(PYTHON) src/check_four_block.py
	$(PYTHON) src/four_block.py --max-m 18 --out $(BUILD)/four-block-small

reproduce-four-block: $(BUILD)/four_block $(BUILD)/carry_pairs
	$(PYTHON) src/check_four_block.py --binary
	$(PYTHON) src/four_block.py
	cmp data/four_block_shells.csv $(BUILD)/four_block_shells.csv
	cmp data/four_block_groups.csv $(BUILD)/four_block_groups.csv
	cmp data/four_block_steps.csv $(BUILD)/four_block_steps.csv

replay-four-block-ternary: $(BUILD)/link_orbit
	mkdir -p $(BUILD)/four-block
	$(PYTHON) src/link_ternary.py > $(BUILD)/four-block/link_ternary.csv
	cmp data/link_ternary.csv $(BUILD)/four-block/link_ternary.csv

$(BUILD)/four-block-figures.pdf: src/plot_four_block.py data/four_block_steps.csv data/four_block_shells.csv | $(BUILD)
	$(PYTHON) src/plot_four_block.py

output/pdf/four-block.pdf: note/four-block.tex $(BUILD)/four-block-figures.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/four-block.pdf $@

.PHONY: continuation check-continuation reproduce-continuation
continuation: output/pdf/continuation.pdf

$(BUILD)/continuation_pairs: CXXFLAGS += -fopenmp -march=native

check-continuation: $(BUILD)/continuation_pairs
	$(PYTHON) src/check_continuation.py
	OMP_NUM_THREADS=2 $(PYTHON) src/continuation_pairs.py --max-m 18 --out $(BUILD)/continuation-small

reproduce-continuation: $(BUILD)/continuation_pairs
	OMP_NUM_THREADS=2 $(PYTHON) src/continuation_pairs.py
	cmp data/continuation_pairs.csv $(BUILD)/continuation_pairs.csv
	cmp data/continuation_late.csv $(BUILD)/continuation_late.csv
	cmp data/continuation_totals.csv $(BUILD)/continuation_totals.csv
	$(PYTHON) src/check_continuation.py

$(BUILD)/continuation-figures.pdf: src/plot_continuation.py data/continuation_pairs.csv data/continuation_totals.csv | $(BUILD)
	$(PYTHON) src/plot_continuation.py

output/pdf/continuation.pdf: note/continuation.tex $(BUILD)/continuation-figures.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/continuation.pdf $@

.PHONY: run-agreements check-run-agreements reproduce-run-agreements
run-agreements: output/pdf/run-agreements.pdf

$(BUILD)/run_agreements: CXXFLAGS += -fopenmp -march=native

check-run-agreements: $(BUILD)/run_agreements
	$(PYTHON) src/check_run_agreements.py
	OMP_NUM_THREADS=2 $(PYTHON) src/run_agreements.py --max-m 18 --out $(BUILD)/runs-small
	$(PYTHON) src/check_run_agreements.py --sample $(BUILD)/runs-small

reproduce-run-agreements: $(BUILD)/run_agreements
	OMP_NUM_THREADS=2 $(PYTHON) src/run_agreements.py
	cmp data/run_moments.csv $(BUILD)/run_moments.csv
	cmp data/run_joint.csv $(BUILD)/run_joint.csv
	cmp data/run_projections.csv $(BUILD)/run_projections.csv
	cmp data/run_windows.csv $(BUILD)/run_windows.csv
	$(PYTHON) src/check_run_agreements.py

$(BUILD)/run-figures.pdf: src/plot_run_agreements.py data/run_moments.csv data/run_joint.csv data/run_windows.csv | $(BUILD)
	$(PYTHON) src/plot_run_agreements.py

output/pdf/run-agreements.pdf: note/run-agreements.tex $(BUILD)/run-figures.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/run-agreements.pdf $@

.PHONY: scatter check-scatter reproduce-scatter
scatter: output/pdf/scatter.pdf

check-scatter: $(BUILD)/scatter
	$(PYTHON) src/check_scatter.py
	$(PYTHON) src/scatter.py --max-m 16 --out $(BUILD)/scatter-small
	$(PYTHON) src/check_scatter.py --sample $(BUILD)/scatter-small

reproduce-scatter: $(BUILD)/scatter
	$(PYTHON) src/scatter.py
	cmp data/scatter_shells.csv $(BUILD)/scatter_shells.csv
	cmp data/scatter_runs.csv $(BUILD)/scatter_runs.csv
	cmp data/scatter_splits.csv $(BUILD)/scatter_splits.csv
	$(PYTHON) src/check_scatter.py

$(BUILD)/scatter-figures.pdf: src/plot_scatter.py data/scatter_shells.csv data/scatter_runs.csv data/scatter_splits.csv | $(BUILD)
	$(PYTHON) src/plot_scatter.py

output/pdf/scatter.pdf: note/scatter.tex $(BUILD)/scatter-figures.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/scatter.pdf $@

.PHONY: continuation-summary check-continuation-summary
continuation-summary: output/pdf/continuation-summary.pdf

$(BUILD)/continuation-summary-figures.pdf: src/plot_continuation_summary.py data/four_block_shells.csv data/scatter_shells.csv | $(BUILD)
	$(PYTHON) src/plot_continuation_summary.py

output/pdf/continuation-summary.pdf: note/continuation-summary.tex $(BUILD)/continuation-summary-figures.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/continuation-summary.pdf $@

check-continuation-summary: continuation-summary
	$(PYTHON) src/check_continuation_summary.py

.PHONY: conditional-h check-conditional-h reproduce-conditional-h
conditional-h: output/pdf/conditional-h.pdf

$(BUILD)/conditional-h-plot.pdf: src/plot_conditional_h.py src/plot_continuation_summary.py data/conditional_h_probabilities.csv | $(BUILD)
	$(PYTHON) src/plot_conditional_h.py

output/pdf/conditional-h.pdf: note/conditional-h.tex $(BUILD)/conditional-h-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/conditional-h.pdf $@

check-conditional-h:
	$(PYTHON) src/check_conditional_h.py

reproduce-conditional-h:
	$(PYTHON) src/conditional_h.py
	$(PYTHON) src/check_conditional_h.py

.PHONY: joint-selections check-joint-selections reproduce-joint-selections
joint-selections: output/pdf/joint-selections.pdf

$(BUILD)/joint_selections: src/joint_selections.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BUILD)/joint-selections-plots.pdf: src/plot_joint_selections.py src/plot_continuation_summary.py data/joint_selections_bases.csv data/joint_selections_unions.csv | $(BUILD)
	$(PYTHON) src/plot_joint_selections.py

output/pdf/joint-selections.pdf: note/joint-selections.tex $(BUILD)/joint-selections-plots.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/joint-selections.pdf $@

check-joint-selections: $(BUILD)/joint_selections
	$(PYTHON) src/check_joint_selections.py

reproduce-joint-selections: $(BUILD)/joint_selections
	$(PYTHON) src/joint_selections.py
	$(PYTHON) src/check_joint_selections.py

.PHONY: middle-trits check-middle-trits reproduce-middle-trits
middle-trits: output/pdf/middle-trits.pdf

$(BUILD)/middle-trits-plots.pdf: src/plot_middle_trits.py src/plot_continuation_summary.py data/middle_trits_levels.csv data/middle_trits_shells.csv | $(BUILD)
	$(PYTHON) src/plot_middle_trits.py

output/pdf/middle-trits.pdf: note/middle-trits.tex $(BUILD)/middle-trits-plots.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/middle-trits.pdf $@

check-middle-trits: $(BUILD)/middle_trits
	$(PYTHON) src/check_middle_trits.py

reproduce-middle-trits: $(BUILD)/middle_trits
	$(PYTHON) src/middle_trits.py
	$(PYTHON) src/check_middle_trits.py

.PHONY: quotient-rectangles check-quotient-rectangles reproduce-quotient-rectangles
quotient-rectangles: output/pdf/quotient-rectangles.pdf

$(BUILD)/quotient_rectangles: src/quotient_rectangles.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BUILD)/quotient-rectangles-plots.pdf: src/plot_quotient_rectangles.py src/plot_continuation_summary.py data/quotient_rectangles.csv | $(BUILD)
	$(PYTHON) src/plot_quotient_rectangles.py

output/pdf/quotient-rectangles.pdf: note/quotient-rectangles.tex $(BUILD)/quotient-rectangles-plots.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/quotient-rectangles.pdf $@

check-quotient-rectangles: $(BUILD)/quotient_rectangles
	$(PYTHON) src/check_quotient_rectangles.py

reproduce-quotient-rectangles: $(BUILD)/quotient_rectangles
	$(PYTHON) src/quotient_rectangles.py
	$(PYTHON) src/check_quotient_rectangles.py

.PHONY: entrance-pasts check-entrance-pasts reproduce-entrance-pasts
entrance-pasts: output/pdf/entrance-pasts.pdf

$(BUILD)/entrance_pasts: src/entrance_pasts.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BUILD)/entrance_mergers: src/entrance_mergers.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BUILD)/entrance_plateau: src/entrance_plateau.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $< -o $@

check-entrance-pasts: $(BUILD)/entrance_mergers $(BUILD)/entrance_pasts $(BUILD)/entrance_plateau
	$(BUILD)/entrance_pasts </dev/null >/dev/null
	$(BUILD)/entrance_plateau --cyclic > $(BUILD)/entrance-cycle-check.csv
	cmp $(BUILD)/entrance-cycle-check.csv data/entrance_cycle.csv
	$(PYTHON) src/check_entrance_pasts.py

reproduce-entrance-pasts: $(BUILD)/entrance_pasts $(BUILD)/entrance_mergers $(BUILD)/quotient_rectangles $(BUILD)/entrance_plateau
	$(PYTHON) src/entrance_pasts.py
	$(BUILD)/entrance_plateau > data/entrance_plateau.csv
	$(BUILD)/entrance_plateau --cyclic > data/entrance_cycle.csv
	$(PYTHON) src/entrance_shells.py
	$(PYTHON) src/check_entrance_pasts.py

$(BUILD)/entrance-plots.pdf: src/plot_entrance_pasts.py src/plot_continuation_summary.py data/entrance_remaining.csv data/entrance_forecasts.csv data/entrance_simulation.csv | $(BUILD)
	$(PYTHON) src/plot_entrance_pasts.py

output/pdf/entrance-pasts.pdf: note/entrance-pasts.tex $(BUILD)/entrance-plots.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/entrance-pasts.pdf $@

.PHONY: sync-pasts check-sync-pasts reproduce-sync-pasts
sync-pasts: output/pdf/sync-pasts.pdf

$(BUILD)/sync_pasts: src/sync_pasts.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $< -o $@

check-sync-pasts: $(BUILD)/entrance_pasts $(BUILD)/sync_pasts
	$(PYTHON) src/check_sync_pasts.py
	$(PYTHON) src/check_sync_depths.py
	$(PYTHON) src/check_sync_windows.py

reproduce-sync-pasts: $(BUILD)/entrance_pasts $(BUILD)/sync_pasts
	$(PYTHON) src/sync_pasts.py
	$(PYTHON) src/sync_depths.py
	$(PYTHON) src/sync_windows.py
	$(PYTHON) src/check_sync_pasts.py
	$(PYTHON) src/check_sync_depths.py
	$(PYTHON) src/check_sync_windows.py

$(BUILD)/sync-plots.pdf: src/plot_sync_pasts.py src/plot_continuation_summary.py data/sync_forecasts.csv data/sync_windows.csv | $(BUILD)
	$(PYTHON) src/plot_sync_pasts.py

output/pdf/sync-pasts.pdf: note/sync-pasts.tex $(BUILD)/sync-plots.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/sync-pasts.pdf $@

.PHONY: address-packing check-address-packing
address-packing: output/pdf/address-packing.pdf

check-address-packing:
	$(PYTHON) src/check_address_packing.py

$(BUILD)/address-packing-plots.pdf: src/plot_address_packing.py src/plot_continuation_summary.py | $(BUILD)
	$(PYTHON) src/plot_address_packing.py

output/pdf/address-packing.pdf: note/address-packing.tex $(BUILD)/address-packing-plots.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/address-packing.pdf $@

.PHONY: address-population check-address-population reproduce-address-population
address-population: output/pdf/address-population.pdf

$(BUILD)/address_population: src/address_population.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) -fopenmp $< -o $@

$(BUILD)/address_pair_counts: src/address_pair_counts.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) -march=native -fopenmp $< -o $@

check-address-population: $(BUILD)/address_population $(BUILD)/address_pair_counts
	$(PYTHON) src/check_address_population.py

reproduce-address-pairs: $(BUILD)/address_pair_counts
	$(PYTHON) src/address_pair_counts.py

.PHONY: reproduce-address-pairs
reproduce-address-population: $(BUILD)/address_population $(BUILD)/address_pair_counts
	$(PYTHON) src/address_population.py
	$(MAKE) reproduce-address-pairs
	$(MAKE) check-address-population

$(BUILD)/address-population-plots.pdf: src/plot_address_population.py src/plot_continuation_summary.py $(wildcard data/address_population_*.csv) | $(BUILD)
	$(PYTHON) src/plot_address_population.py

output/pdf/address-population.pdf: note/address-population.tex $(BUILD)/address-population-plots.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/address-population.pdf $@

.PHONY: intermediate check-intermediate reproduce-intermediate reproduce-intermediate-pairs reproduce-intermediate-spectrum
intermediate: output/pdf/intermediate.pdf

$(BUILD)/intermediate_pairs $(BUILD)/intermediate_spectrum: CXXFLAGS += -march=native -fopenmp

check-intermediate: $(BUILD)/intermediate_pairs $(BUILD)/intermediate_spectrum
	$(PYTHON) src/check_intermediate.py

reproduce-intermediate-pairs: $(BUILD)/intermediate_pairs
	$(PYTHON) src/intermediate.py

reproduce-intermediate-spectrum: $(BUILD)/intermediate_spectrum
	$(PYTHON) src/intermediate_spectrum.py
	$(PYTHON) src/intermediate_local.py --raw

reproduce-intermediate: reproduce-intermediate-pairs reproduce-intermediate-spectrum
	$(MAKE) check-intermediate

$(BUILD)/intermediate-plots.pdf: src/plot_intermediate.py src/plot_continuation_summary.py $(wildcard data/intermediate_*.csv) | $(BUILD)
	$(PYTHON) src/plot_intermediate.py

output/pdf/intermediate.pdf: note/intermediate.tex $(BUILD)/intermediate-plots.pdf
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/intermediate.pdf $@

.PHONY: exceptional check-exceptional reproduce-exceptional
exceptional: output/pdf/exceptional.pdf

$(BUILD)/intermediate_pairs $(BUILD)/exceptional_intervals: src/intermediate_shell.h
$(BUILD)/exceptional_lists: CXXFLAGS += -march=native -fopenmp
$(BUILD)/exceptional_intervals $(BUILD)/exceptional_peaks: CXXFLAGS += -march=native
EXCEPTIONAL_BINS := $(addprefix $(BUILD)/,exceptional_lists exceptional_intervals exceptional_peaks intermediate_pairs intermediate_spectrum)

check-exceptional: $(EXCEPTIONAL_BINS)
	$(PYTHON) src/check_exceptional.py

reproduce-exceptional: $(EXCEPTIONAL_BINS)
	$(PYTHON) src/exceptional.py
	$(PYTHON) src/exceptional_masks.py
	$(PYTHON) src/exceptional_drift.py
	$(PYTHON) src/exceptional_splits.py
	$(MAKE) check-exceptional

$(BUILD)/exceptional-plots.pdf: src/plot_exceptional.py src/plot_continuation_summary.py $(wildcard data/exceptional_*.csv) | $(BUILD)
	$(PYTHON) src/plot_exceptional.py

output/pdf/exceptional.pdf: note/exceptional.tex $(BUILD)/exceptional-plots.pdf
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/exceptional.pdf $@

.PHONY: parity-splits check-parity-splits reproduce-parity-splits
parity-splits: output/pdf/parity-splits.pdf
$(BUILD)/parity_split_scan: CXXFLAGS += -march=native -fopenmp
$(BUILD)/parity_split_count: CXXFLAGS += -march=native
PARITY_SPLIT_BINS := $(BUILD)/parity_split_scan $(BUILD)/parity_split_count

check-parity-splits: $(PARITY_SPLIT_BINS)
	$(PYTHON) src/check_parity_splits.py

reproduce-parity-splits: $(PARITY_SPLIT_BINS)
	$(PYTHON) src/parity_splits.py
	$(PYTHON) src/parity_split_scores.py
	$(MAKE) check-parity-splits

$(BUILD)/parity-split-plots.pdf: src/plot_parity_splits.py src/plot_continuation_summary.py $(wildcard data/parity_splits_*.csv) | $(BUILD)
	$(PYTHON) src/plot_parity_splits.py

output/pdf/parity-splits.pdf: note/parity-splits.tex $(BUILD)/parity-split-plots.pdf
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/parity-splits.pdf $@

.PHONY: sparse-siblings check-sparse-siblings reproduce-sparse-siblings
sparse-siblings: output/pdf/sparse-siblings.pdf
$(BUILD)/sparse_siblings: CXXFLAGS += -march=native -fopenmp

check-sparse-siblings: $(BUILD)/sparse_siblings
	$(PYTHON) src/check_sparse_siblings.py

reproduce-sparse-siblings: $(BUILD)/sparse_siblings
	$(PYTHON) src/sparse_siblings.py
	$(PYTHON) src/sparse_gap_tests.py
	$(MAKE) check-sparse-siblings

$(BUILD)/sparse-figures.pdf: src/plot_sparse_siblings.py src/plot_continuation_summary.py src/sparse_siblings.py $(wildcard data/sparse_siblings_*.csv) | $(BUILD)
	$(PYTHON) src/plot_sparse_siblings.py

output/pdf/sparse-siblings.pdf: note/sparse-siblings.tex $(BUILD)/sparse-figures.pdf
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/sparse-siblings.pdf $@

.PHONY: translated-gaps check-translated-gaps reproduce-translated-gaps
translated-gaps: output/pdf/translated-gaps.pdf
$(BUILD)/translated_gaps: CXXFLAGS += -march=native -fopenmp

check-translated-gaps: $(BUILD)/translated_gaps
	$(PYTHON) src/check_translated_gaps.py

reproduce-translated-gaps: $(BUILD)/translated_gaps
	$(PYTHON) src/translated_gaps.py
	$(PYTHON) src/translated_rank.py
	$(PYTHON) src/translated_residues.py
	$(PYTHON) src/translated_early.py
	$(MAKE) check-translated-gaps

$(BUILD)/gap-plots.pdf: src/plot_translated_gaps.py src/plot_continuation_summary.py src/translated_gaps.py $(wildcard data/translated_gaps_*.csv) | $(BUILD)
	$(PYTHON) src/plot_translated_gaps.py

output/pdf/translated-gaps.pdf: note/translated-gaps.tex $(BUILD)/gap-plots.pdf
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/translated-gaps.pdf $@

.PHONY: recurring-deficits check-recurring-deficits reproduce-recurring-deficits
recurring-deficits: output/pdf/recurring-deficits.pdf
$(BUILD)/recurring_deficits: CXXFLAGS += -march=native -fopenmp

check-recurring-deficits: $(BUILD)/recurring_deficits
	$(PYTHON) src/check_recurring_deficits.py

reproduce-recurring-deficits: $(BUILD)/recurring_deficits
	$(PYTHON) src/deficit_sample.py
	$(PYTHON) src/deficit_tests.py
	$(PYTHON) src/deficit_explore.py
	$(PYTHON) src/deficit_credits.py
	$(PYTHON) src/deficit_certificates.py
	$(PYTHON) src/deficit_validate.py
	$(PYTHON) src/deficit_windows.py
	$(PYTHON) src/deficit_returns.py
	$(MAKE) check-recurring-deficits

$(BUILD)/deficit-plots.pdf: src/plot_recurring_deficits.py src/plot_continuation_summary.py src/deficit_sample.py $(wildcard data/recurring_deficits_*.csv) | $(BUILD)
	$(PYTHON) src/plot_recurring_deficits.py

output/pdf/recurring-deficits.pdf: note/recurring-deficits.tex $(BUILD)/deficit-plots.pdf
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/recurring-deficits.pdf $@

.PHONY: post-mark check-post-mark reproduce-post-mark
post-mark: output/pdf/post-mark.pdf

$(BUILD)/post-mark/distance: src/post_mark_distance.cpp
	mkdir -p $(BUILD)/post-mark
	$(CXX) $(CXXFLAGS) $< -o $@

check-post-mark:
	$(PYTHON) src/post_mark_bounds.py
	$(PYTHON) src/check_post_mark.py

reproduce-post-mark: $(BUILD)/post-mark/distance
	$(PYTHON) src/post_mark.py short
	$(PYTHON) src/post_mark.py long
	$(PYTHON) src/check_post_mark.py --write
	$(PYTHON) src/post_mark_bounds.py

$(BUILD)/post-mark/figures.pdf: src/plot_post_mark.py $(wildcard data/post_mark_*.csv)
	mkdir -p $(BUILD)/post-mark
	$(PYTHON) src/plot_post_mark.py

output/pdf/post-mark.pdf: note/post-mark.tex $(BUILD)/post-mark/figures.pdf
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD)/post-mark $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD)/post-mark $<
	cp $(BUILD)/post-mark/post-mark.pdf $@

.PHONY: johnson check-johnson reproduce-johnson
johnson: output/pdf/johnson.pdf

$(BUILD)/johnson/pairs: src/johnson_pairs.cpp
	mkdir -p $(BUILD)/johnson
	$(CXX) $(CXXFLAGS) $< -o $@

check-johnson:
	$(PYTHON) src/check_johnson.py

reproduce-johnson: $(BUILD)/johnson/pairs
	$(PYTHON) src/johnson_thresholds.py > $(BUILD)/johnson/thresholds.txt
	$(BUILD)/johnson/pairs < $(BUILD)/johnson/thresholds.txt
	$(PYTHON) src/johnson_data.py
	$(PYTHON) src/johnson_lp.py --search
	$(PYTHON) src/check_johnson.py

$(BUILD)/johnson/figures.pdf: src/plot_johnson.py $(wildcard data/johnson_*.csv)
	mkdir -p $(BUILD)/johnson
	$(PYTHON) src/plot_johnson.py

output/pdf/johnson.pdf: note/johnson.tex $(BUILD)/johnson/figures.pdf
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD)/johnson $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD)/johnson $<
	cp $(BUILD)/johnson/johnson.pdf $@

.PHONY: sparse-parity check-sparse-parity reproduce-sparse-parity
sparse-parity: output/pdf/sparse-parity.pdf

$(BUILD)/sparse-parity/scan: src/sparse_parity.cpp
	mkdir -p $(BUILD)/sparse-parity
	$(CXX) $(CXXFLAGS) $< -o $@ -lgmpxx -lgmp

check-sparse-parity:
	$(PYTHON) src/check_sparse_parity.py

reproduce-sparse-parity: $(BUILD)/sparse-parity/scan
	$(BUILD)/sparse-parity/scan
	$(PYTHON) src/sparse_parity.py
	$(PYTHON) src/check_sparse_parity.py

$(BUILD)/sparse-parity/figures.pdf: src/plot_sparse_parity.py $(wildcard data/sparse_parity_*.csv)
	mkdir -p $(BUILD)/sparse-parity
	$(PYTHON) src/plot_sparse_parity.py

output/pdf/sparse-parity.pdf: note/sparse-parity.tex $(BUILD)/sparse-parity/figures.pdf
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD)/sparse-parity $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD)/sparse-parity $<
	cp $(BUILD)/sparse-parity/sparse-parity.pdf $@

.PHONY: companion-switching check-companion-switching ten-histories check-ten-histories reproduce-ten-histories audit-ten-histories
companion-switching:
	$(MAKE) -C experiments/companion-switching paper
	cp experiments/companion-switching/build/switching.pdf output/pdf/companion-switching.pdf

check-companion-switching:
	cd experiments/companion-switching && $(PYTHON) verify.py ../..

TEN := $(BUILD)/ten-histories
TEN96 := $(TEN)/large
ten-histories: output/pdf/ten-histories.pdf

$(TEN)/scan: src/ten_histories.cpp src/ten_counts.h
	mkdir -p $(TEN)
	$(CXX) $(CXXFLAGS) $< -o $@ -lgmpxx -lgmp

$(TEN)/joint: src/ten_large.cpp
	mkdir -p $(TEN)
	$(CXX) $(CXXFLAGS) $< -o $@

$(TEN)/audit: src/ten_audit.cpp
	mkdir -p $(TEN)
	$(CXX) $(CXXFLAGS) $< -o $@ -lgmpxx -lgmp

check-ten-histories:
	$(PYTHON) src/check_ten_histories.py

audit-ten-histories: $(TEN)/audit
	$(TEN)/audit data/ten96

# Regenerate in build/ and compare to every released data table.
reproduce-ten-histories: $(TEN)/scan $(TEN)/joint $(TEN)/audit
	mkdir -p $(TEN)/registered $(TEN)/independent $(TEN96)
	$(TEN)/scan $(TEN)/registered $(TEN)
	$(PYTHON) src/ten_intersections.py $(TEN)/registered $(TEN)
	$(TEN)/joint $(TEN)/registered $(TEN) $(TEN)/independent
	cmp $(TEN)/registered/ten_joint.csv $(TEN)/independent/ten_joint.csv
	cp $(TEN)/independent/ten_half.csv $(TEN)/independent/ten_broad.csv $(TEN)/independent/ten_degrees.csv $(TEN)/registered/
	for f in data/ten_*.csv; do cmp "$$f" "$(TEN)/registered/$$(basename "$$f")" || exit 1; done
	$(TEN)/scan $(TEN)/independent $(TEN)/independent 84
	for f in $(TEN)/84_*; do cmp "$$f" "$(TEN)/independent/$$(basename "$$f")" || exit 1; done
	$(TEN)/scan $(TEN96) $(TEN96) 96
	$(TEN)/joint $(TEN96) $(TEN96) $(TEN96)
	$(PYTHON) src/ten_witness.py $(TEN96) $(TEN96)
	$(PYTHON) src/ten_coverage.py $(TEN96) $(TEN96)
	for f in data/ten96/ten_*.csv; do cmp "$$f" "$(TEN96)/$$(basename "$$f")" || exit 1; done
	$(TEN)/audit data/ten96
	$(PYTHON) src/check_ten_histories.py

$(TEN)/figures.pdf: src/plot_ten_histories.py $(wildcard data/ten96/*.csv)
	mkdir -p $(TEN)
	$(PYTHON) src/plot_ten_histories.py

output/pdf/ten-histories.pdf: note/ten-histories.tex $(TEN)/figures.pdf
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(TEN) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(TEN) $<
	cp $(TEN)/ten-histories.pdf $@

PC := $(BUILD)/partner-coverage
.PHONY: partner-coverage check-partner-coverage compare-partner-coverage audit-partner-coverage reproduce-partner-coverage
partner-coverage: output/pdf/partner-coverage.pdf

$(PC)/coverage: src/partner_coverage.cpp
	mkdir -p $(PC)
	$(CXX) $(CXXFLAGS) -march=native $< -o $@ -lgmpxx -lgmp

check-partner-coverage:
	$(PYTHON) src/check_partner_coverage.py

# These two targets use scratch files created by reproduce-partner-coverage.
audit-partner-coverage:
	$(PYTHON) src/audit_partner_coverage.py $(PC)

compare-partner-coverage:
	for f in data/partner-coverage/*.csv data/partner-coverage/*/*.csv; do cmp "$$f" "$(PC)/$${f#data/partner-coverage/}" || exit 1; done

reproduce-partner-coverage: $(TEN)/scan $(PC)/coverage
	set -e; for m in 88 92 96; do \
		d=$(PC)/$$m; mkdir -p $$d; \
		$(TEN)/scan $$d $$d $$m coverage; \
		$(PC)/coverage $$d $$d $$d; \
	done
	mkdir -p $(PC)/reference
	$(TEN)/scan $(PC)/reference $(PC)/reference 96
	$(PC)/coverage $(PC)/reference $(PC)/reference $(PC)/reference
	$(PYTHON) src/partner_summary.py $(PC)
	$(PYTHON) src/partner_peel.py $(PC)/96 $(PC)
	$(MAKE) compare-partner-coverage audit-partner-coverage check-partner-coverage

$(PC)/figures.pdf: src/plot_partner_coverage.py data/partner-coverage/96/coverage.csv
	mkdir -p $(PC)
	$(PYTHON) src/plot_partner_coverage.py

output/pdf/partner-coverage.pdf: note/partner-coverage.tex $(PC)/figures.pdf
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(PC) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(PC) $<
	cp $(PC)/partner-coverage.pdf $@

SW := $(BUILD)/sixteen-windows
.PHONY: sixteen-windows check-sixteen-windows compare-sixteen-windows audit-sixteen-windows reproduce-sixteen-windows
sixteen-windows: output/pdf/sixteen-windows.pdf

$(SW)/scan: src/sixteen_windows.cpp
	mkdir -p $(SW)
	$(CXX) $(CXXFLAGS) -march=native $< -o $@ -lgmpxx -lgmp

check-sixteen-windows:
	$(PYTHON) src/check_sixteen_windows.py

audit-sixteen-windows:
	$(PYTHON) src/audit_sixteen_windows.py

compare-sixteen-windows:
	for f in data/sixteen-windows/*.csv data/sixteen-windows/*/*.csv; do cmp "$$f" "$(SW)/$${f#data/sixteen-windows/}" || exit 1; done

reproduce-sixteen-windows: $(SW)/scan
	set -e; for m in 72 76 80; do mkdir -p $(SW)/$$m; $(SW)/scan $$m $(SW)/$$m; done
	$(PYTHON) src/sixteen_summary.py $(SW)
	$(PYTHON) src/sixteen_control.py $(SW)
	$(MAKE) compare-sixteen-windows check-sixteen-windows audit-sixteen-windows

$(SW)/figures.pdf: src/plot_sixteen_windows.py data/sixteen-windows/distribution.csv data/sixteen-windows/control.csv
	mkdir -p $(SW)
	$(PYTHON) src/plot_sixteen_windows.py

output/pdf/sixteen-windows.pdf: note/sixteen-windows.tex $(SW)/figures.pdf
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(SW) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(SW) $<
	cp $(SW)/sixteen-windows.pdf $@

SO := $(BUILD)/sparse-occupancy
.PHONY: sparse-occupancy check-sparse-occupancy compare-sparse-occupancy audit-sparse-occupancy reproduce-sparse-occupancy

sparse-occupancy: output/pdf/sparse-occupancy.pdf

$(SO)/scan: src/sparse_occupancy.cpp
	mkdir -p $(SO)
	$(CXX) $(CXXFLAGS) $< -o $@

check-sparse-occupancy:
	$(PYTHON) src/check_sparse_occupancy.py

compare-sparse-occupancy:
	for f in populations pairs forecasts; do cmp "data/sparse-occupancy/$$f.csv" "$(SO)/$$f.csv" || exit 1; done

$(SO)/tables.stamp: $(SO)/scan src/sparse_occupancy.py
	$(PYTHON) src/sparse_occupancy.py scan 16 20 24 28 32 36
	$(PYTHON) src/sparse_occupancy.py tables
	touch $@

audit-sparse-occupancy: $(SO)/tables.stamp
	$(PYTHON) src/audit_sparse_occupancy.py

reproduce-sparse-occupancy: $(SO)/scan
	$(PYTHON) src/sparse_occupancy.py scan 16 20 24 28 32 36
	$(PYTHON) src/sparse_occupancy.py tables
	touch $(SO)/tables.stamp
	$(MAKE) compare-sparse-occupancy check-sparse-occupancy audit-sparse-occupancy

$(SO)/figures.pdf: src/plot_sparse_occupancy.py data/sparse-occupancy/populations.csv data/sparse-occupancy/pairs.csv
	mkdir -p $(SO)
	$(PYTHON) src/plot_sparse_occupancy.py

output/pdf/sparse-occupancy.pdf: note/sparse-occupancy.tex $(SO)/figures.pdf
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(SO) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(SO) $<
	cp $(SO)/sparse-occupancy.pdf $@
