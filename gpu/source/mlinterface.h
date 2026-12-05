extern int32_t init_ml_ressources(
    int32_t rank,
    int32_t devID,
    char *model_file,
    int32_t debug,
    int32_t port,
    int32_t use_lambda,
    float qtot,
    float qligand,
    int32_t gc_stride,
    int32_t nat,
    int32_t *species,
    int32_t nligand,
    int32_t *index_ligand);

extern int32_t init_dmts(
    const char *model_file2,
    const char *forces_key,
    const char *virial_keys,
    float force_max);

extern int32_t get_model_cutoff(
    const char *model_file,
    float *cutoff);

extern int32_t ml_models(
    uint64_t coord,
    uint64_t energy,
    uint64_t gradient,
    uint64_t vir,
    float *cell,
    uint64_t species,
    uint64_t l1,
    uint64_t l2,
    uint64_t dist,
    uint64_t dv,
    uint64_t trueat,
    int32_t natm,
    int32_t model_padding,
    int32_t natm_full,
    int32_t dograd,
    int32_t use_lambda,
    float elambda,
    float vlambda,
    uint64_t alch_group,
    uint64_t dedle,
    uint64_t dedlv,
    char *model_file_cur,
    uint64_t stream);
