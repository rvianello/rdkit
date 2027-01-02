//
//  Copyright (c) 2016, Riccardo Vianello
//  All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are
// met:
//
//     * Redistributions of source code must retain the above copyright
//       notice, this list of conditions and the following disclaimer.
//     * Redistributions in binary form must reproduce the above
//       copyright notice, this list of conditions and the following
//       disclaimer in the documentation and/or other materials provided
//       with the distribution.
//     * Neither the name of the authors nor the names of their contributors
//       may be used to endorse or promote products derived from this software
//       without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
// "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
// LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
// A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
// OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
// SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
// LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
// DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
// THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
// (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
// OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//

#include <postgres.h>

#include <access/gin.h>
#include <access/reloptions.h>
#include <access/stratnum.h>
#include <fmgr.h>

#include "rdkit.h"
#include "bitstring.h"
#include "guc.h"
#include "cache.h"

static const int MIN_NKEYS = 1;
static const int MAX_NKEYS = 256;
static const int DEFAULT_NKEYS = 128;

static const int MIN_NROWS = 1;
static const int MAX_NROWS = 256;
static const int DEFAULT_NROWS = 4;

static const int MIN_SEED = 0;
static const int MAX_SEED = 2147483647;
static const int DEFAULT_SEED = 0;

static const int MIN_MIN_MATCHING_KEYS = 1;
static const int MAX_MIN_MATCHING_KEYS = 256;
static const int DEFAULT_MIN_MATCHING_KEYS = 1;


typedef struct GinBfpOptions
{
    int32 vl_len_; /* varlena header (do not touch directly!) */
    int nkeys;  /* number of hash keys per entry (also the number of bands in the minhash signature) */
    int nrows; /* number of rows in each minhash signature band */
    int seed; /* initializer for the minhash signature generator */
    int min_matching_keys; /* minimum number of matching hash keys */ 
} GinBfpOptions;

PGDLLEXPORT Datum gin_bfp_options(PG_FUNCTION_ARGS);
PG_FUNCTION_INFO_V1(gin_bfp_options);
Datum gin_bfp_options(PG_FUNCTION_ARGS)
{
  local_relopts *relopts = (local_relopts *) PG_GETARG_POINTER(0);

  init_local_reloptions(relopts, sizeof(GinBfpOptions));
  add_local_int_reloption(relopts, "nkeys", "number of hash keys per entry (also the number of bands in the minhash signature)",
                          DEFAULT_NKEYS, MIN_NKEYS, MAX_NKEYS,
                          offsetof(GinBfpOptions, nkeys));
  add_local_int_reloption(relopts, "nrows", "number of rows in each minhash signature band",
                          DEFAULT_NROWS, MIN_NROWS, MAX_NROWS,
                          offsetof(GinBfpOptions, nrows));
  add_local_int_reloption(relopts, "seed", "initializer for the minhash signature generator",
                          DEFAULT_SEED, MIN_SEED, MAX_SEED,
                          offsetof(GinBfpOptions, seed));
  add_local_int_reloption(relopts, "min_matching_keys", "minimum number of matching hash keys",
                          DEFAULT_MIN_MATCHING_KEYS, MIN_MIN_MATCHING_KEYS, MAX_MIN_MATCHING_KEYS,
                          offsetof(GinBfpOptions, min_matching_keys));

  PG_RETURN_VOID();
}

PGDLLEXPORT Datum gin_bfp_extract(PG_FUNCTION_ARGS);
PG_FUNCTION_INFO_V1(gin_bfp_extract);
Datum gin_bfp_extract(PG_FUNCTION_ARGS) {
  CBfp bfp;

  fcinfo->flinfo->fn_extra =
      searchBfpCache(fcinfo->flinfo->fn_extra, fcinfo->flinfo->fn_mcxt,
                     PG_GETARG_DATUM(0), NULL, &bfp, NULL);
  int32 *nkeys = (int32 *)PG_GETARG_POINTER(1);

  int nkeys_opt = DEFAULT_NKEYS;
  int nrows_opt = DEFAULT_NROWS;
  int seed_opt = DEFAULT_SEED;

  if (PG_HAS_OPCLASS_OPTIONS()) {
    GinBfpOptions *options = (GinBfpOptions *) PG_GET_OPCLASS_OPTIONS();
    nkeys_opt = options->nkeys;
    nrows_opt = options->nrows;
    seed_opt = options->seed;
  }

  *nkeys = nkeys_opt;

  int *keys = calcBitmapTanimotoHashKeys(bfp, nkeys_opt, nrows_opt, seed_opt);
  Datum *res = (Datum *)palloc(sizeof(Datum) * nkeys_opt);
  for (int i = 0; i < nkeys_opt; ++i) {
    res[i] = Int32GetDatum(keys[i]);
  }
  pfree(keys);

  PG_RETURN_POINTER(res);
}

PGDLLEXPORT Datum gin_bfp_consistent(PG_FUNCTION_ARGS);
PG_FUNCTION_INFO_V1(gin_bfp_consistent);
Datum gin_bfp_consistent(PG_FUNCTION_ARGS) {
  bool *check = (bool *)PG_GETARG_POINTER(0);
  /* StrategyNumber strategy = PG_GETARG_UINT16(1); */
  /* Bfp *query = PG_GETARG_BFP_P(2); */
  int32 nkeys = PG_GETARG_INT32(3);
  /* Pointer *extra_data = (Pointer *) PG_GETARG_POINTER(4); */
  bool *recheck = (bool *)PG_GETARG_POINTER(5);
  /* Datum * queryKeys = PG_GETARG_POINTER(6); */
  /* bool *nullFlags = (bool *) PG_GETARG_POINTER(7); */

  int min_matching_keys_opt = DEFAULT_MIN_MATCHING_KEYS;

  if (PG_HAS_OPCLASS_OPTIONS()) {
    GinBfpOptions *options = (GinBfpOptions *) PG_GET_OPCLASS_OPTIONS();
    min_matching_keys_opt = options->min_matching_keys;
  }

  bool result = false;

  int32 i, matching = 0;
  for (i = 0; i < nkeys; ++i) {
    if (check[i] == true) {
      ++matching;
    }
    if (matching >= min_matching_keys_opt) {
      result = true;
      break;
    }
  }

  *recheck = result;

  PG_RETURN_BOOL(result);
}

PGDLLEXPORT Datum gin_bfp_triconsistent(PG_FUNCTION_ARGS);
PG_FUNCTION_INFO_V1(gin_bfp_triconsistent);
Datum gin_bfp_triconsistent(PG_FUNCTION_ARGS) {
  GinTernaryValue *check = (GinTernaryValue *)PG_GETARG_POINTER(0);
  /* StrategyNumber strategy = PG_GETARG_UINT16(1); */
  /* Bfp *query = PG_GETARG_BFP_P(2); */
  int32 nkeys = PG_GETARG_INT32(3);
  /* Pointer *extra_data = (Pointer *) PG_GETARG_POINTER(4); */
  /* Datum * queryKeys = PG_GETARG_POINTER(5); */
  /* bool *nullFlags = (bool *) PG_GETARG_POINTER(6); */

  int min_matching_keys_opt = DEFAULT_MIN_MATCHING_KEYS;

  if (PG_HAS_OPCLASS_OPTIONS()) {
    GinBfpOptions *options = (GinBfpOptions *) PG_GET_OPCLASS_OPTIONS();
    min_matching_keys_opt = options->min_matching_keys;
  }

  GinTernaryValue result = GIN_FALSE;

  int32 i, matchingMaybe = 0;
  for (i = 0; i < nkeys; ++i) {
    if (check[i] == GIN_TRUE || check[i] == GIN_MAYBE) {
      ++matchingMaybe;
    }
    if (matchingMaybe >= min_matching_keys_opt) {
      result = GIN_MAYBE;
      break;
    }
  }

  PG_RETURN_GIN_TERNARY_VALUE(result);
}
