global_load = 0
pending_result = None
# ml_models status for a direct force above ML-FORCE-MAX (MOD_mlpot.f90)
ForceOverflowStatus = 3
try:
    import traceback
    from time import time, sleep
    import sys
    import os
    import site

    # mlbuilder.py exposes the environment's site-packages through PYTHONPATH,
    # where .pth files (e.g. editable installs) are not processed. Libraries
    # starting helper interpreters (e.g. cuda-pathfinder via CuPy) also need
    # sys.executable to be the environment's python, not the system one.
    for _site_dir in os.environ.get("PYTHONPATH", "").split(os.pathsep):
        if _site_dir.endswith("site-packages") and os.path.isdir(_site_dir):
            site.addsitedir(_site_dir)
            _python = os.path.normpath(
                os.path.join(_site_dir, "..", "..", "..", "bin", "python")
            )
            if os.path.isfile(_python):
                sys.executable = _python
    import numpy as np
    import gc
    import yaml

    try:
        from mlplugin import ffi
    except:
        ffi = lambda: None
        ffi.def_extern = lambda: lambda a: a
        print("Warning: mlplugin not found, ffi was defined as dummy object")
        global_load = 1

    try:
        print(sys.argv[0])
    except:
        sys.argv.append("mlinterface.py")

    # _default_model_dir is modified by mlbuilder.py to point to the Tinker intallation directory
    # _default_model_dir = "."
    # try:
    #     _model_dir = os.environ["TINKER_ML_DIR"]
    # except:
    #     # print("TINKER_ML_DIR environment variable not set."
    #     #  ," Using default model directory: "+_default_model_dir, flush=True)
    #     _model_dir = _default_model_dir
    _ctype2dtype = {}

    class GPUPointer:
        def __init__(self, ptr: int, size: int, dtype: np.dtype, device: int = 0):
            self.ptr = ptr
            self.size = size
            self.dtype = np.dtype(dtype)
            self.device = device
            self.__cuda_array_interface__ = {
                "shape": (self.size,),
                "typestr": self.dtype.str,
                "data": (int(self.ptr), False),
                "stream": None,
                "version": 3,
            }

    def load_modules(
        rank: int = 0,
        devId: int = 0,
        port: int = 45321,
    ) -> int:
        """Load modules according to the model to initialize"""

        #### load CuPy
        try:
            global cp
            import cupy as cp

        except Exception as exp:
            print("Exception: Failed to load cupy with exception:", exp, flush=True)
            return 2

        #### load jax
        try:
            global jax, jnp
            # The device is shared with the OpenACC data of the same rank and with the
            # other ranks of the node: grow the XLA pool on demand instead of reserving
            # 75% of the device at start. A value set by the user is kept.
            os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
            import jax
            import jax.numpy as jnp

            if port >= 0:
                if port == 0:
                    import socket
                    from contextlib import closing

                    sleep(np.abs(np.random.normal() + rank))
                    with closing(
                        socket.socket(socket.AF_INET, socket.SOCK_STREAM)
                    ) as s:
                        s.bind(("localhost", 0))
                        s.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
                        port = s.getsockname()[1]
                else:
                    port = port + rank

                jax.distributed.initialize(
                    coordinator_address=f"localhost:{port}",
                    num_processes=1,
                    process_id=0,
                    local_device_ids=devId,
                )

                device = jax.devices("gpu")[0]
                port_str = f", port {port}"

            else:
                device = jax.devices("gpu")[devId]
                port_str = ""

            if rank<4:
                print(f" rank {rank}, jax device", device, port_str, flush=True)
            jax.config.update("jax_default_device", device)
            jax.config.update("jax_default_matmul_precision", "highest")
        except Exception as exp:
            print("Exception: Failed to load jax with exception:", exp, flush=True)
            return 1

        ### load fennol
        try:
            global fennol, au, PERIODIC_TABLE
            import fennol
            from fennol.utils import AtomicUnits as au
            from fennol.utils.periodic_table import PERIODIC_TABLE
        except Exception as exp:
            print("Exception: Failed to load fennol with exception:", exp, flush=True)
            return 3

        return 0

    def build_ctypes_converters() -> int:
        """Build dictionary of numpy type correspondance with ctypes"""
        try:
            _ctype2dtype["int32_t"] = np.int32
            _ctype2dtype["int64_t"] = np.int64
            _ctype2dtype["uint32_t"] = np.uint32
            _ctype2dtype["uint64_t"] = np.uint64
            _ctype2dtype["float"] = np.float32
            _ctype2dtype["double"] = np.float64

            return 0
        except Exception as err:
            print("Exception: Failed to build ctypes with exception:", err, flush=True)
            # print(traceback.format_exc(),flush=True)
            return 1

    def asarray(ptr, shape, **kwargs):
        length = np.prod(shape)
        T = ffi.getctype(ffi.typeof(ptr).item)
        if T not in _ctype2dtype:
            raise RuntimeError("Cannot create an array for element type: %s" % T)
        a = np.frombuffer(
            ffi.buffer(ptr, length * ffi.sizeof(T)), _ctype2dtype[T]
        ).reshape(
            shape, **kwargs
        )  # , order="F")
        return a

    def copy_to_tinker(ptr, array, stream):
        # Copy a ready JAX buffer into a Tinker buffer on its selected stream.
        cp.cuda.runtime.memcpyAsync(
            ptr, array.unsafe_buffer_pointer(), array.nbytes,
            cp.cuda.runtime.memcpyDeviceToDevice, int(stream),
        )

    def asJaxArray(ptr, ctype, shape):
        length = np.prod(shape)
        T = GPUPointer(ptr, length, _ctype2dtype[ctype])
        return jnp.asarray(T, copy=False).reshape(shape)

    def infer_force_outputs(model):
        # Force outputs declared by the model's modules: PAIR_FORCES outputs,
        # direct_forces_key of physical terms, and `add` modules summing them.
        modules = {name: dict(cfg) for name, cfg in model._input_args["modules"].items()}
        leaves, sums = [], {}
        for name, cfg in modules.items():
            kind = str(cfg.get("module_name", "")).upper()
            if kind == "PAIR_FORCES":
                leaves.append(cfg.get("output_key") or name)
            elif cfg.get("direct_forces_key"):
                leaves.append(cfg["direct_forces_key"])
            elif kind == "ADD" and cfg.get("keys") and all(
                key in leaves or key in sums for key in cfg["keys"]
            ):
                sums[cfg.get("output_key") or name] = list(cfg["keys"])

        def virial_keys_of(key):
            if key in sums:
                return [v for part in sums[key] for v in virial_keys_of(part)]
            return [key + "_virial_tensor"]

        consumed = {key for parts in sums.values() for key in parts}
        final = [key for key in [*leaves, *sums] if key not in consumed]
        return final, virial_keys_of

    class Model:
        def __init__(self, model_file, gradient_keys, forces_key="",
                     virial_keys=(), force_max=0.0, allow_force_only=False):
          model = fennol.load(model_file)
          self.model = model
          self.first_eval = True
          self.inputs = None
          self.energy_multiplier = au.KCALPERMOL / model.Ha_to_model_energy
          self.forces_key = None
          self.force_max = float(force_max)
          self._init_caches()

          if forces_key or not model.energy_terms:
              if not allow_force_only:
                  raise ValueError(
                      f"{model_file} has no energy terms: a force-only model "
                      "can only be used as ML-MODEL2 with DMTS"
                  )
              self._init_direct_forces(model_file, forces_key, virial_keys)
              return
          if virial_keys or self.force_max > 0.0:
              raise ValueError(
                  "ML-VIRIAL-KEY2 and ML-FORCE-MAX apply to a force-only "
                  f"ML-MODEL2, but {model_file} has energy terms "
                  f"{list(model.energy_terms)}"
              )

          self.energy_and_gradient = model.get_gradient_function(
              *gradient_keys, jit=False, variables_as_input=True
          )

        def _init_caches(self):
          # Inputs that rarely change are kept on the device between calls.
          self.static_inputs = {}
          self.constants = {}
          self.cell_key = None
          self.evaluation = None
          self.evaluation_key = None

        def device_constants(self, nat, nb_atoms_full, cell):
          key = (nat, nb_atoms_full)
          if self.constants.get("key") != key:
              self.constants = {
                  "key": key,
                  "natoms": jnp.asarray([nat], dtype=jnp.int32),
                  "batch_index": jnp.concatenate((
                      jnp.zeros(nat, dtype=jnp.int32),
                      jnp.ones(nb_atoms_full - nat, dtype=jnp.int32),
                  )),
                  "total_charge": jnp.asarray(qtot, dtype=jnp.float32),
              }
          cell_key = cell.tobytes()
          if self.cell_key != cell_key:
              self.cell_key = cell_key
              self.cells = jnp.asarray(cell)
              self.reciprocal_cells = jnp.asarray(np.linalg.inv(cell))
          return {
              "natoms": self.constants["natoms"],
              "batch_index": self.constants["batch_index"],
              "total_charge": self.constants["total_charge"],
              "cells": self.cells,
              "reciprocal_cells": self.reciprocal_cells,
          }

        def _build_evaluation(self, state, use_lambda):
          # One jitted call: preprocessing, model, unit scaling and flattening.
          model = self.model
          multiplier = np.float32(self.energy_multiplier)
          forces_key = self.forces_key
          virial_keys = getattr(self, "virial_keys", [])
          energy_and_gradient = getattr(self, "energy_and_gradient", None)

          @jax.jit
          def evaluate(variables, inputs):
              inputs = {**inputs, "true_atoms": inputs["true_atoms"].astype(bool)}
              inputs = model.preprocessing.process(state, inputs)
              overflow = jnp.any(jnp.asarray([
                  jnp.asarray(value["overflow"]) for value in inputs.values()
                  if isinstance(value, dict) and "overflow" in value
              ] or [False]))
              zero = jnp.zeros(1, dtype=jnp.float32)
              if forces_key is not None:
                  output = model._apply(variables, inputs)
                  forces = output[forces_key]
                  gradient = -forces
                  vir = sum(output[key][0] for key in virial_keys)
                  # Direct forces have no strain derivative: keep the
                  # symmetric part, independent of the tensor orientation.
                  vir = 0.5 * (vir + vir.T)
                  energies = jnp.zeros(forces.shape[0], dtype=jnp.float32)
                  dedle = dedlv = zero
                  force_norm_max = jnp.where(
                      inputs["true_atoms"], jnp.linalg.norm(forces, axis=-1), 0.0
                  ).max()
              else:
                  _, de, output = energy_and_gradient(variables, inputs)
                  gradient = de["coordinates"]
                  vir = jax.ops.segment_sum(
                      gradient[:, :, None] * inputs["coordinates"][:, None, :],
                      inputs["batch_index"],
                      num_segments=len(inputs["natoms"]),
                  )[0] + jnp.matmul(de["cells"][0].T, inputs["cells"][0])
                  energies = output["atomic_energies"]
                  dedle = de["alch_elambda"].reshape(1) if use_lambda else zero
                  dedlv = de["alch_vlambda"].reshape(1) if use_lambda else zero
                  force_norm_max = jnp.zeros((), dtype=jnp.float32)

              def scaled(value):
                  return (multiplier * value).astype(jnp.float32).reshape(-1)

              return {
                  "gradient": scaled(gradient), "vir": scaled(vir),
                  "energies": scaled(energies), "dedle": scaled(dedle),
                  "dedlv": scaled(dedlv), "force_norm_max": multiplier * force_norm_max,
                  "overflow": overflow,
              }

          return evaluate

        def evaluate(self, inputs, use_lambda):
          state = self.model.preproc_state
          if self.evaluation_key is None or self.evaluation_key[0] is not state or \
                  self.evaluation_key[1] != use_lambda:
              self.evaluation = self._build_evaluation(state, use_lambda)
              self.evaluation_key = (state, use_lambda)
          result = self.evaluation(self.model.variables, inputs)
          if bool(result["overflow"]):
              # A graph outgrew its capacity: reallocate as before, then redo.
              inputs_ = self.model.preprocessing.process(
                  state, {**inputs, "true_atoms": inputs["true_atoms"].astype(bool)}
              )
              new_state, state_up, _, _ = self.model.preprocessing.check_reallocate(
                  state, inputs_
              )
              print("rank", rank, ": nblist overflow => reallocating nblist")
              print("   size updates:", state_up)
              self.model.preproc_state = new_state
              return self.evaluate(inputs, use_lambda)
          return jax.block_until_ready(result)

        def _init_direct_forces(self, model_file, forces_key, virial_keys):
          # Non-conservative model: forces are a model output, not -dE/dx.
          model = self.model
          final, virial_keys_of = infer_force_outputs(model)
          self.keys_origin = "keywords"
          if not forces_key:
              if len(final) != 1:
                  raise ValueError(
                      f"cannot infer the force output of {model_file} "
                      f"(candidates: {final}); set ML-FORCES-KEY2"
                  )
              forces_key = final[0]
              self.keys_origin = "model"
          if not virial_keys:
              virial_keys = virial_keys_of(forces_key)
              if self.keys_origin == "keywords":
                  self.keys_origin = "keywords and model"
          self.forces_key = forces_key
          self.virial_keys = list(virial_keys)

        def check_direct_outputs(self, inputs):
          # Name the missing keys at the first call instead of failing in jit.
          shapes = jax.eval_shape(self.model._apply, self.model.variables, inputs)
          missing = [
              key for key in [self.forces_key, *self.virial_keys]
              if key not in shapes
          ]
          if missing:
              raise ValueError(
                  f"model outputs {missing} not found; force outputs declared "
                  f"by the model: {infer_force_outputs(self.model)[0]}; all "
                  f"outputs: {sorted(k for k in shapes if not k.startswith('_'))}"
              )



except Exception as err:
    global_load = 1
    try:
        import traceback

        print(traceback.format_exc(), flush=True)
    except:
        pass
    print("Failed global initialization with exception:", err, flush=True)

# -------------------------------------------------------------------------------
# define actual interface


@ffi.def_extern()
def init_ml_ressources(rank_, devID, model_file_, debug_int, port, use_lambda_int, qtot_, qligand_, gc_stride_,
    nat, species_ptr, nligand, index_ligand_ptr):
    ierr = 0
    try:
        if global_load != 0:
            return 1
        init_time = time()
        debug = debug_int != 0
        model_file = ffi.string(model_file_).decode("UTF-8").strip()

        global verbose
        verbose = debug
        global rank
        rank = rank_
        if debug and rank == 0:
            print(" init ML ressources", rank, model_file, debug_int, flush=True)

        load_err = load_modules(rank,devID, port)
        if load_err != 0:
            return 10 + load_err

        ctype_err = build_ctypes_converters()
        if ctype_err != 0:
            return 20 + ctype_err
        
        global ml_config
        ml_config = {}
        if os.path.exists("mlconfig.yaml"):
            with open("mlconfig.yaml", "r") as f:
                ml_config = yaml.safe_load(f)
            print("mlconfig.yaml", ml_config, flush=True)

        # if debug:
        #     print(f'TINKER_ML_DIR="{_model_dir}"')
        global use_lambda_in, gradient_keys
        use_lambda = use_lambda_int != 0
        use_lambda_in = use_lambda
        gradient_keys = ["coordinates", "cells"]
        if use_lambda:
            gradient_keys = gradient_keys + ["alch_elambda", "alch_vlambda"]

        ## load model
        model = Model(model_file, gradient_keys)

        global model_dict
        model_dict = {
            model_file: model
        }
        

        ## setup system info
        global qtot, qligand
        qtot = float(qtot_)
        qligand = float(qligand_)

        global gc_stride
        gc_stride = gc_stride_

        global ncalls
        ncalls = 0

        nat = int(nat)
        species = asarray(species_ptr, [nat])

        global species_set, species_count
        species_set, species_count = np.unique(species, return_counts=True)

        if rank == 0:
            print(" species_set", species_set.tolist(), "species_count", species_count.tolist(), flush=True)

        if use_lambda:
            nligand = int(nligand)
            index_ligand = asarray(index_ligand_ptr, [nligand]) - 1
            print("ligand indices",index_ligand.tolist(), flush=True)
            species_ligand = species[index_ligand]
            global species_ligand_count
            species_ligand_set, species_ligand_count_ = np.unique(species_ligand, return_counts=True)
            species_ligand_count = np.zeros(len(species_set), dtype=int)
            for i, s in enumerate(species_set):
                for j,sl in enumerate(species_ligand_set):
                    if s == sl:
                        species_ligand_count[i] = species_ligand_count_[j]
                        break
            print("species_ligand_count", species_ligand_count.tolist(), flush=True)

        

        if verbose:
            print(f" init ML ressources done {time()-init_time} s".format(), flush=True)
        if rank == 0:
            print("", flush=True)
            print(" *****    Using ML potential engine    ***** ", flush=True)
            print("", flush=True)
    except Exception as err:
        ierr = 1
        if rank < 4:
            print(">>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>", flush=True)
            print(traceback.format_exc(), flush=True)
            print("<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<", flush=True)
        # raise Exception('init_ml_ressources:'+str(err))
    return ierr

@ffi.def_extern()
def init_dmts(
    model_file2,
    forces_key_,
    virial_keys_,
    force_max,
):
    try:
        global model_dict, gradient_keys
        model_file2 = ffi.string(model_file2).decode("UTF-8").strip()
        forces_key = ffi.string(forces_key_).decode("UTF-8").strip()
        virial_keys = ffi.string(virial_keys_).decode("UTF-8").split()
        if model_file2 in model_dict:
            if forces_key or virial_keys or force_max > 0.0:
                raise ValueError(
                    "ML-FORCES-KEY2, ML-VIRIAL-KEY2 and ML-FORCE-MAX need a "
                    "force-only ML-MODEL2 distinct from ML-MODEL"
                )
            return 0

        model2 = Model(
            model_file2, gradient_keys, forces_key, virial_keys, force_max,
            allow_force_only=True,
        )
        model_dict[model_file2] = model2
        if model2.forces_key is not None and rank == 0:
            limit = (f", ML-FORCE-MAX {model2.force_max:g} kcal/mol/A"
                     if model2.force_max > 0.0 else "")
            print(
                f" DMTS model 2 is force-only (non-conservative): forces"
                f" '{model2.forces_key}', virial {model2.virial_keys}"
                f" (from {model2.keys_origin}){limit}",
                flush=True,
            )
        return 0

    except Exception as err:
        ierr = 1
        if rank < 4:
            print(">>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>", flush=True)
            print(traceback.format_exc(), flush=True)
            print("<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<", flush=True)
        # raise Exception('init_ml_ressources:'+str(err))
    return ierr

@ffi.def_extern()
def get_model_cutoff(
    model_file_,
    cutoff_ptr,
):
    try:
        if "model_dict" not in globals():
            return 1

        model_file = ffi.string(model_file_).decode("UTF-8").strip()
        if model_file not in model_dict:
            return 1

        metadata = getattr(model_dict[model_file].model, "cutoff", None)
        if metadata is None:
            return 2
        if isinstance(metadata, (bool, str, bytes)):
            return 3

        value = np.asarray(metadata)
        if value.ndim != 0 or not np.issubdtype(value.dtype, np.number):
            return 3

        cutoff = float(value)
        if not np.isfinite(cutoff):
            return 4
        if cutoff <= 0.0:
            return 5

        cutoff_ptr[0] = cutoff
        return 0
    except Exception:
        if globals().get("rank", 0) < 4:
            print(traceback.format_exc(), flush=True)
        return 6

@ffi.def_extern()
def ml_models(
    coord_ptr,
    atm_ener_ptr,
    gradient_ptr,
    vir_ptr,
    cell_ptr,
    atm_sp_ptr,
    neigh1Idx_ptr,
    neigh2Idx_ptr,
    dist_ptr,
    dxyz_ptr,
    trueat_ptr,
    nat,
    model_padding,
    nb_atoms_full,
    dograd_int,
    use_lambda_int,
    alch_elambda,
    alch_vlambda,
    alch_group_ptr,
    dedle_ptr,
    dedlv_ptr,
    model_file_cur,
    stream,
):
    ierr = 0
    try:
        dograd = dograd_int != 0
        use_lambda = use_lambda_int != 0
        assert nb_atoms_full >= nat, "nb_atoms_full < nat"

        global model_dict, pending_result
        # The Fortran caller waits on this stream before the next callback.
        pending_result = None
        model_file_cur = ffi.string(model_file_cur).decode("UTF-8").strip()
        if model_file_cur not in model_dict:
            raise ValueError(f"{model_file_cur} was not initialized")
        model_cur = model_dict[model_file_cur]

        # Tinker buffers, wrapped without copies; constants come from caches.
        inputs = {
            **model_cur.device_constants(nat, nb_atoms_full, asarray(cell_ptr, [1, 3, 3])),
            "species": asJaxArray(atm_sp_ptr, "int32_t", [nb_atoms_full]),
            "coordinates": asJaxArray(coord_ptr, "float", [nb_atoms_full, 3]),
            "true_atoms": asJaxArray(trueat_ptr, "int32_t", [nb_atoms_full]),
            "graph": {
                "edge_src": asJaxArray(neigh1Idx_ptr, "int32_t", [model_padding]),
                "edge_dst": asJaxArray(neigh2Idx_ptr, "int32_t", [model_padding]),
                "d12": asJaxArray(dist_ptr, "float", [model_padding]),
                "pbc_shifts": asJaxArray(dxyz_ptr, "float", [model_padding, 3]),
                "overflow": False,
                "keep_graph": True,
            },
        }
        if use_lambda:
            inputs["alch_group"] = asJaxArray(alch_group_ptr, "int32_t", [nb_atoms_full])
            inputs["alch_elambda"] = jnp.asarray(float(alch_elambda), dtype=jnp.float32)
            inputs["alch_vlambda"] = jnp.asarray(float(alch_vlambda), dtype=jnp.float32)
            inputs["alch_ligand_charge"] = jnp.asarray(qligand, dtype=jnp.float32)

        if model_cur.first_eval:
            model_cur.first_eval = False
            model_cur.static_inputs = {
                **ml_config,
                "recompute_species_index": True,
                "species_set": species_set,
                "species_count": species_count,
                "flags": {"recompute_species_index": None},
            }
            if use_lambda:
                model_cur.static_inputs["species_ligand_count"] = species_ligand_count
            example = {**model_cur.static_inputs, **inputs,
                       "true_atoms": inputs["true_atoms"].astype(bool)}
            example, _ = model_cur.model.reinitialize_preprocessing(example_data=example)
            if model_cur.forces_key is not None:
                model_cur.check_direct_outputs(example)
        inputs = {**model_cur.static_inputs, **inputs}

        if dograd:
            result = model_cur.evaluate(inputs, use_lambda)
            copy_to_tinker(gradient_ptr, result["gradient"], stream)
            copy_to_tinker(vir_ptr, result["vir"], stream)
            copy_to_tinker(atm_ener_ptr, result["energies"], stream)
            if use_lambda:
                copy_to_tinker(dedle_ptr, result["dedle"], stream)
                copy_to_tinker(dedlv_ptr, result["dedlv"], stream)
            pending_result = result
            if model_cur.force_max > 0.0:
                force_norm_max = float(result["force_norm_max"])
                if force_norm_max > model_cur.force_max:
                    if rank < 4:
                        print(
                            f" rank {rank}: model 2 force {force_norm_max:.4g}"
                            f" kcal/mol/A exceeds ML-FORCE-MAX"
                            f" {model_cur.force_max:.4g}",
                            flush=True,
                        )
                    ierr = ForceOverflowStatus
            del result
        else:
            # energies only (no forces): the original preprocessing path
            state = model_cur.model.preproc_state
            inputs_ = model_cur.model.preprocessing.process(
                state, {**inputs, "true_atoms": inputs["true_atoms"].astype(bool)}
            )
            model_cur.model.preproc_state, _, inputs_, _ = (
                model_cur.model.preprocessing.check_reallocate(state, inputs_)
            )
            if model_cur.forces_key is not None:
                energies = jnp.zeros(nb_atoms_full, dtype=jnp.float32)
            else:
                _, output = model_cur.model._total_energy(model_cur.model.variables, inputs_)
                energies = model_cur.energy_multiplier * output["atomic_energies"]
            energies.block_until_ready()
            copy_to_tinker(atm_ener_ptr, energies, stream)
            pending_result = energies
            del inputs_

        del inputs
        global ncalls
        ncalls += 1
        if ncalls % gc_stride == 0:
            gc.collect()

    except Exception as err:
        ierr = 1
        if rank ==0:
            print(">>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>", flush=True)
            print(traceback.format_exc(), flush=True)
            print("<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<", flush=True)
        # raise Exception("ml_models "+str(err))
    return ierr
