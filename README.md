# qpQOASES embedded

[![CI](https://github.com/mvukov/qpoases_embedded/actions/workflows/main.yml/badge.svg?branch=master)](https://github.com/mvukov/qpoases_embedded/actions/workflows/main.yml)

This is an unofficial fork of [qpOASES](https://github.com/coin-or/qpOASES)
QP solver. The starting point was the embedded version of the solver that
can be found in [ACADO toolkit](https://github.com/acado/acado).

Results of refactoring:
- Zero static and global variables: all solver core memory is allocated at
  object creation. This makes possible to have multiple instances running in
  different threads in the same process.
- The solver operates only on its own memory. There are zero copies of external
  data during solver operation.
- Copying of internal memory during solver execution has been dramatically
  reduced.
- Printing is pulled out of the solver. User can provide callbacks to get info
  during solver execution.
- Dead and rarely used code has been removed.

## Usage with Bazel

The project uses [Bzlmod](https://bazel.build/external/module); `WORKSPACE` is
not supported. The module is not published in the Bazel Central Registry, so add
the following to your `MODULE.bazel`:

```starlark
bazel_dep(name = "qpoases_embedded", version = "0.1.0")
git_override(
    module_name = "qpoases_embedded",
    commit = "<commit SHA>",
    remote = "https://github.com/mvukov/qpoases_embedded.git",
)
```

Then depend on `@qpoases_embedded//:qpoases_embedded`.

## Development

Build everything and run the tests:

```sh
bazel test //...
```

After changing `test/requirements.txt`, update the Python lock file:

```sh
bazel run //test:requirements.update
```
