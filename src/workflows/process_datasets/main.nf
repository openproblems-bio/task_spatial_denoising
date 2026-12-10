include { findArgumentSchema } from "${meta.resources_dir}/helper.nf"

workflow auto {
  findStates(params, meta.config)
    // the spillover version of a dataset gets an id of its own (as process_dataset tags its
    // dataset_id), so that it is published next to the clean version and not over it
    | map { id, state ->
      def frac = (state.spillover_frac ?: 0) as double
      def suffix = "_spillover" + Math.round(100 * frac)
      [frac > 0 && !id.endsWith(suffix) ? id + suffix : id, state]
    }
    | meta.workflow.run(
      auto: [publish: "state"]
    )
}

workflow run_wf {
  take:
  input_ch

  main:
  output_ch = input_ch

    | check_dataset_with_schema.run(
      fromState: { id, state ->
        def schema = findArgumentSchema(meta.config, "input")
        def schemaYaml = tempFile("schema.yaml")
        writeYaml(schema, schemaYaml)
        [
          "input": state.input,
          "schema": schemaYaml
        ]
      },
      toState: { id, output, state ->
        // read the output to see if dataset passed the qc
        def checks = readYaml(output.output)
        state + [
          "dataset": checks["exit_code"] == 0 ? state.input : null,
        ]
      }
    )

    // remove datasets which didn't pass the schema check
    | filter { id, state ->
      state.dataset != null
    }

    | process_dataset.run(
      fromState: { id, state ->
        // only the arguments that are set, so process_dataset uses its own defaults otherwise
        [input: state.dataset, spillover_frac: state.spillover_frac, n_obs_limit: state.n_obs_limit]
          .findAll { key, value -> value != null }
      },
      toState: [
        output_train: "output_train",
        output_solution: "output_solution"
      ]
    )

    // only output the files for which an output file was specified
    | setState(["output_train", "output_solution"])

  emit:
  output_ch
}
