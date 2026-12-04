"""Global checkpoint boundary for direct scientific commands."""

from __future__ import annotations

from contextvars import ContextVar
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

from rich.console import Console

from postgwas.config.loader import canonical_module_name
from postgwas.core.checkpointing import (
    CheckpointAuditLogger,
    ExecutionCheckpoint,
    NoOwnedCheckpointOutputs,
    checkpoint_content_arguments,
    checkpoint_content_configuration,
    discover_input_files,
    software_identity,
)
from postgwas.core.errors import StartupFailure
from postgwas.core.paths import configured_output_path, validate_filename_component


_ACTIVE_CHECKPOINT: ContextVar[ExecutionCheckpoint | None] = ContextVar(
    "active_direct_checkpoint", default=None,
)


def establish_checkpoint_input_baseline(
    *, paths: Sequence[Path] | None = None, defer: Sequence[Path] = (),
) -> None:
    """Fingerprint inputs once module-specific startup validation has passed."""
    checkpoint = _ACTIVE_CHECKPOINT.get()
    if checkpoint is None:
        return
    try:
        checkpoint.establish_input_baseline(paths=paths, defer=defer)
    except (OSError, RuntimeError) as exc:
        raise RuntimeError(
            "Input checksum preflight failed. %s" % exc
        ) from exc


def _runtime_controls(configuration, arguments: Sequence[str]) -> tuple[bool, bool]:
    resume = bool(configuration.run.resume)
    overwrite = bool(configuration.run.overwrite)
    for argument in arguments:
        if argument == "--resume":
            resume = True
        elif argument == "--overwrite":
            overwrite = True
    return resume, overwrite


def _checkpoint_configuration(
    configuration,
    module_name: str,
    public_command: str,
    arguments: Sequence[str],
) -> dict[str, Any]:
    canonical = canonical_module_name(module_name)
    resolved = checkpoint_content_configuration(configuration)
    return {
        "command": public_command,
        "arguments": checkpoint_content_arguments(arguments),
        "run": resolved["run"],
        "execution": resolved["execution"],
        "logging": resolved["logging"],
        "resources": resolved["resources"],
        "module": getattr(configuration.modules, canonical).model_dump(mode="json"),
    }


def _record_partial(
    checkpoint: ExecutionCheckpoint,
    logger: CheckpointAuditLogger,
    command: str,
    error: BaseException | None,
    diagnostics: Sequence[Path],
) -> None:
    if not checkpoint.should_record_partial:
        return
    try:
        checkpoint.write(
            status="PARTIAL",
            excluded_outputs=diagnostics,
            metrics={
                "error_type": type(error).__name__ if error is not None else "exit",
                "error": str(error) if error is not None else "non-zero return code",
            },
        )
    except NoOwnedCheckpointOutputs:
        return
    except Exception as checkpoint_error:
        logger.record(
            "FAILED",
            command,
            action="record_partial_checkpoint",
            error="%s: %s"
            % (type(checkpoint_error).__name__, checkpoint_error),
        )


def run_direct_with_checkpoint(
    operation: Callable[[], Any],
    *,
    module_name: str,
    public_command: str,
    arguments: Sequence[str],
    configuration,
    output_directory: str | Path,
    console: Console | None = None,
    additional_inputs: Mapping[str, str | Path] | None = None,
    explicit_resource_inventory: bool = False,
) -> Any:
    """Run or safely resume one complete direct-command scientific boundary."""
    validate_filename_component(public_command, "direct command")
    output_root = Path(output_directory).expanduser().resolve()
    policy = configuration.run.resume_policy
    checkpoint_root = configured_output_path(
        output_root,
        str(policy.checkpoint_directory),
        error_type=ValueError,
    )
    manifest = configured_output_path(
        checkpoint_root,
        policy.direct_manifest,
        error_type=ValueError,
        command=public_command,
    )
    audit_path = configured_output_path(
        checkpoint_root,
        policy.audit_log,
        error_type=ValueError,
    )
    logger = CheckpointAuditLogger(audit_path, console=console)
    canonical = canonical_module_name(module_name)
    module_configuration = getattr(configuration.modules, canonical)
    excluded_paths = [output_root]
    if explicit_resource_inventory and configuration.resources.root is not None:
        # Keep explicit files under the resource root while skipping its walk.
        excluded_paths.append(configuration.resources.root)
    inputs = discover_input_files(
        list(arguments),
        module_configuration,
        configuration.resources,
        list((additional_inputs or {}).values()),
        excluded_paths=excluded_paths,
        excluded_roots=(checkpoint_root,),
    )
    resume, overwrite = _runtime_controls(configuration, arguments)
    checkpoint = ExecutionCheckpoint(
        manifest_path=manifest,
        output_root=output_root,
        artifact_root=output_root,
        identity={
            "scope": "direct",
            "stage": "direct_%s" % public_command,
            "module": canonical,
            "command": public_command,
        },
        configuration=_checkpoint_configuration(
            configuration, module_name, public_command, arguments,
        ),
        inputs=inputs,
        policy=policy,
        resume=resume,
        overwrite=overwrite,
        logger=logger,
        software=software_identity(
            list(arguments), module_configuration, configuration.resources,
        ),
        error_type=RuntimeError,
    )

    decision = checkpoint.prepare()
    if decision.action == "resume":
        return 0

    logging = configuration.logging
    screen_log = configured_output_path(output_root, logging.screen_log_file)
    diagnostics = (
        screen_log,
        configured_output_path(output_root, logging.filename),
        configured_output_path(screen_log.parent, logging.filename),
        configured_output_path(output_root, logging.file_validation.direct_report_file, command=public_command),
    )
    token = _ACTIVE_CHECKPOINT.set(checkpoint)
    try:
        result = operation()
    except SystemExit as exc:
        if exc.code in (None, 0):
            _finalize_checkpoint(checkpoint, logger, public_command, exit_code=0)
        else:
            _record_partial(checkpoint, logger, public_command, exc, diagnostics)
        raise
    except BaseException as exc:
        _record_partial(checkpoint, logger, public_command, exc, diagnostics)
        raise
    finally:
        _ACTIVE_CHECKPOINT.reset(token)

    failed = (
        isinstance(result, int)
        and not isinstance(result, bool)
        and result != 0
    )
    if failed:
        if not isinstance(result, StartupFailure):
            _record_partial(checkpoint, logger, public_command, None, diagnostics)
        return result
    _finalize_checkpoint(
        checkpoint, logger, public_command, return_type=type(result).__name__,
    )
    return result


def _finalize_checkpoint(
    checkpoint: ExecutionCheckpoint,
    logger: CheckpointAuditLogger,
    command: str,
    **metrics: Any,
) -> None:
    try:
        checkpoint.write(status="COMPLETED", metrics=metrics)
    except NoOwnedCheckpointOutputs as exc:
        logger.record("SKIP", command, reason=str(exc))
    except (OSError, RuntimeError) as exc:
        logger.record("FAILED", command, action="finalize_checkpoint", error=str(exc))
        raise RuntimeError(
            "Checkpoint finalization failed. Existing outputs were preserved. %s" % exc
        ) from exc


__all__ = ["establish_checkpoint_input_baseline", "run_direct_with_checkpoint"]
