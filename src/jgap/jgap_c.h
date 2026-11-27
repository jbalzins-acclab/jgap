#ifndef JGAP_C_H
#define JGAP_C_H

#ifdef __cplusplus
extern "C" {
#endif

#if defined(_WIN32)
#    define JGAP_C_API __declspec(dllexport)
#elif defined(__GNUC__) || defined(__clang__)
#    define JGAP_C_API __attribute__((visibility("default")))
#else
#    define JGAP_C_API
#endif

/** Radial basis identifiers matching QUIP SOAP options. */
typedef enum jgap_soap_radial_basis_t {
    JGAP_SOAP_RADIAL_EQUISPACED_GAUSS = 0,
    JGAP_SOAP_RADIAL_GTO = 1,
    JGAP_SOAP_RADIAL_POLY = 2
} jgap_soap_radial_basis_t;

/**
 * Create a persistent single-center SOAP descriptor evaluator from explicit parameters.
 * Precomputes the radial overlap/Cholesky transform once and pre-allocates a reusable
 * resident scratch workspace on the returned handle.
 *
 * @param cutoff                     Interaction cutoff radius (> 0).
 * @param cutoff_transition_width    Cosine cutoff transition width (> 0).
 * @param l_max                      Maximum spherical harmonic angular degree (>= 0).
 * @param n_max                      Number of radial basis functions (>= 1).
 * @param atom_sigma                 Atomic Gaussian width (> 0; QUIP `atom_gaussian_width`).
 * @param radial_basis               `JGAP_SOAP_RADIAL_EQUISPACED_GAUSS` (0), `GTO` (1), or `POLY` (2).
 * @param central_weight             Weight of central atom reference density.
 * @param central_reference_all_species Non-zero to place central density in all species channels.
 * @param normalise                  Non-zero to normalise descriptor vector to unit L2 norm.
 * @param do_two_l_plus_one          Non-zero to divide power spectrum elements by sqrt(2*l + 1).
 * @param n_species                  Number of elements in `species_Z` (>= 1).
 * @param species_Z                  Array of `n_species` atomic numbers.
 * @return Opaque handle on success, or NULL on error (see `jgap_last_error()`).
 */
JGAP_C_API void* jgap_soap_create(
    double cutoff,
    double cutoff_transition_width,
    int l_max,
    int n_max,
    double atom_sigma,
    int radial_basis,
    double central_weight,
    int central_reference_all_species,
    int normalise,
    int do_two_l_plus_one,
    int n_species,
    const int* species_Z
);

/**
 * Create a persistent single-center SOAP descriptor evaluator from a QUIP descriptor
 * string (e.g. "soap cutoff=11.51 l_max=3 n_max=4 cutoff_transition_width=.5
 * atom_gaussian_width=1.0 n_Z=1 n_species=1 species_Z={47} Z={47}").
 *
 * Applies QUIP defaults when fields are omitted (`EquispacedGauss` radial basis,
 * `normalise = true`, `do_two_l_plus_one = true`, and `central_reference_all_species = true`
 * when `n_species == 1`).
 *
 * @return Opaque handle on success, or NULL on error (see `jgap_last_error()`).
 */
JGAP_C_API void* jgap_soap_create_from_quip_str(const char* quip_soap_str);

/**
 * Return the SOAP descriptor dimension (`d`), or 0 if `handle` is NULL.
 */
JGAP_C_API int jgap_soap_dim(const void* handle);

/**
 * Evaluate the value-only SOAP descriptor for a single center atom from precomputed
 * minimum-image neighbor displacement vectors `rel_xyz = r_neigh - r_center`.
 * Performs zero heap allocations per call.
 *
 * @param handle    Opaque handle from `jgap_soap_create` or `jgap_soap_create_from_quip_str`.
 * @param center_Z  Atomic number of the center atom.
 * @param rel_xyz   Flat array of `3 * n_neigh` doubles `[dx0, dy0, dz0, dx1, ...]`.
 * @param neigh_Z   Array of `n_neigh` atomic numbers.
 * @param n_neigh   Number of neighbors.
 * @param desc_out  Caller-owned buffer of length >= `jgap_soap_dim(handle)`.
 * @return 0 on success, non-zero error code on failure (see `jgap_last_error()`).
 */
JGAP_C_API int jgap_soap_eval_center(
    void* handle,
    int center_Z,
    const double* rel_xyz,
    const int* neigh_Z,
    int n_neigh,
    double* desc_out
);

/**
 * Evaluate the value-only SOAP descriptor for a single center atom inside an LAE cell,
 * computing minimum-image displacements around atom `center_idx_0based`.
 * Supports arbitrary 3x3 cells and per-axis periodic boundary conditions.
 * Performs zero heap allocations per call.
 *
 * @param handle            Opaque handle from `jgap_soap_create*`.
 * @param cell_3x3          9 doubles `[ax, ay, az, bx, by, bz, cx, cy, cz]` (identical
 *                          to Fortran column-major `lattice(3,3)` and C row-major `cell[3][3]`).
 * @param pbc_3             3 ints `[pbc_a, pbc_b, pbc_c]` (non-zero = periodic), or NULL for non-periodic.
 * @param pos_3xn           Flat array of `3 * n_atoms` Cartesian coordinates `[x0, y0, z0, ...]`.
 * @param Z_n               Array of `n_atoms` atomic numbers.
 * @param n_atoms           Total number of atoms in the LAE.
 * @param center_idx_0based 0-based index of the target central atom.
 * @param desc_out          Caller-owned buffer of length >= `jgap_soap_dim(handle)`.
 * @return 0 on success, non-zero error code on failure (see `jgap_last_error()`).
 */
JGAP_C_API int jgap_soap_eval_lae(
    void* handle,
    const double* cell_3x3,
    const int* pbc_3,
    const double* pos_3xn,
    const int* Z_n,
    int n_atoms,
    int center_idx_0based,
    double* desc_out
);

/**
 * Destroy a SOAP handle and release all associated resident memory. Safe with NULL.
 */
JGAP_C_API void jgap_soap_destroy(void* handle);

/**
 * Return a thread-local null-terminated error string describing the last C API failure.
 */
JGAP_C_API const char* jgap_last_error(void);

#ifdef __cplusplus
}
#endif

#endif
