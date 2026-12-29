import importlib.metadata
from types import SimpleNamespace

import numpy as np
import pytest
from pydantic import ValidationError

import molop.config as config_module


@pytest.fixture(autouse=True)
def isolate_config_effects(monkeypatch):
    logger = config_module.moloplogger
    monkeypatch.setattr(
        logger, "handlers", [h for h in logger.handlers if h is not config_module.file_handler]
    )
    monkeypatch.setattr(config_module, "file_handler", None)
    monkeypatch.setattr(
        type(config_module.dofconfig), "enable_ipython_integration", lambda _self, _enable: None
    )

    yield
    if config_module.file_handler is not None:
        config_module.file_handler.close()


def test_config_init_false_branches(monkeypatch, tmp_path):
    logger = config_module.moloplogger
    dof_calls = []
    monkeypatch.setattr(
        type(config_module.dofconfig),
        "enable_ipython_integration",
        lambda _self, enable: dof_calls.append(enable),
    )

    config = config_module.MolOPConfig(
        show_progress_bar=False,
        log_to_file=True,
        log_file_path=str(tmp_path / "molop.log"),
        use_dof_effect_drawer=False,
    )

    assert config.show_progress_bar is False
    assert config.log_to_file is True
    assert config_module.stream_handler not in logger.handlers
    assert config_module.file_handler in logger.handlers
    assert dof_calls == [False]
    config.set_dof_effect_drawer(True)
    assert config.use_dof_effect_drawer is True
    config.set_dof_effect_drawer(False)
    assert config.use_dof_effect_drawer is False
    assert dof_calls == [False, True, False]


@pytest.mark.parametrize(
    "options,rdkit,openbabel",
    [
        pytest.param({}, "disable", "stop", id="suppressed-by-default"),
        pytest.param(
            {"suppress_rdkit_logs": False, "suppress_openbabel_logs": False},
            "enable",
            "start",
            id="reenabled",
        ),
    ],
)
def test_native_logging_policy(monkeypatch, options, rdkit, openbabel):
    calls = []

    class FakeRDLogger:
        @staticmethod
        def DisableLog(pattern):
            calls.append(("rdkit", "disable", pattern))

        @staticmethod
        def EnableLog(pattern):
            calls.append(("rdkit", "enable", pattern))

    class FakeErrorLog:
        def StopLogging(self):
            calls.append(("openbabel", "stop"))

        def StartLogging(self):
            calls.append(("openbabel", "start"))

    monkeypatch.setattr(config_module, "RDLogger", FakeRDLogger)
    monkeypatch.setattr(
        config_module,
        "pybel",
        SimpleNamespace(ob=SimpleNamespace(obErrorLog=FakeErrorLog())),
    )

    config = config_module.MolOPConfig(**options)
    assert config.suppress_rdkit_logs is (rdkit == "disable")
    assert config.suppress_openbabel_logs is (openbabel == "stop")
    assert calls == [("rdkit", rdkit, "rdApp.*"), ("openbabel", openbabel)]


def test_set_n_jobs_boundaries(monkeypatch):
    monkeypatch.setattr(config_module, "available_cpu_count", lambda: 8)

    config = config_module.MolOPConfig(max_jobs=6)

    assert config.set_n_jobs(3) == 3
    assert config.set_n_jobs(99) == 6
    assert config.set_n_jobs(0) == 6
    assert config.set_n_jobs(-4) == 6
    for fn in (config.set_n_jobs, config.set_molgr_n_jobs):
        assert type(fn(np.int32(1))) is int
        assert fn(-1, task_count=np.int32(3)) == 3
        assert fn(0, task_count=0) == 1
        assert fn(2, task_count=1) == 2
        assert fn(-1, task_count=100) == fn(-1)
        with pytest.raises(ValueError, match="task_count"):
            fn(-1, task_count=-1)
        for invalid in (True, np.bool_(True), 1.0, -0.75):
            with pytest.raises(TypeError, match="n_jobs"):
                fn(invalid)
            with pytest.raises(TypeError, match="task_count"):
                fn(-1, task_count=invalid)
    with pytest.raises(ValidationError):
        config.max_jobs = True


def test_reconstruction_failure_policy_is_exposed_and_applied(monkeypatch):
    monkeypatch.setattr(
        config_module.MOLGR_CONFIG.interface,
        "reconstruction_failure_policy",
        "raise",
    )
    config = config_module.MolOPConfig(reconstruction_failure_policy="return_suspicious")

    assert config.reconstruction_failure_policy == "return_suspicious"
    assert config.apply_molgr_reconstruction_policy() == "return_suspicious"
    assert config_module.MOLGR_CONFIG.interface.reconstruction_failure_policy == (
        "return_suspicious"
    )


@pytest.mark.parametrize(
    ("available", "expected"),
    [(1, 1), (2, 1), (3, 2), (4, 2), (8, 5), (24, 16)],
)
def test_molgr_parallelism_uses_two_thirds_of_available_cpu(monkeypatch, available, expected):
    monkeypatch.setattr(config_module, "available_cpu_count", lambda: available)

    config = config_module.MolOPConfig(max_jobs=None)

    assert config.effective_max_jobs == available
    assert config.set_n_jobs(-1) == config.set_n_jobs(100) == available
    assert config.effective_molgr_max_jobs == expected
    assert config.set_molgr_n_jobs(-1) == expected
    assert config.set_molgr_n_jobs(99) == expected


def test_molgr_parallelism_also_respects_max_jobs(monkeypatch):
    monkeypatch.setattr(config_module, "available_cpu_count", lambda: 12)

    config = config_module.MolOPConfig(max_jobs=4)

    assert config.effective_molgr_max_jobs == 4
    assert config.set_molgr_n_jobs(99) == 4


@pytest.mark.parametrize("limit,expected", [(8, 8), (0, 1)])
def test_available_cpu_count_respects_joblib_limit_and_minimum(monkeypatch, limit, expected):
    monkeypatch.setattr(config_module, "joblib_cpu_count", lambda: limit)
    assert config_module.available_cpu_count() == expected


def test_available_cpu_count_matches_joblib_runtime_limit():
    assert config_module.available_cpu_count() == config_module.joblib_cpu_count()


def test_runtime_metadata_declares_psutil_for_affinity_fallback():
    requirements = importlib.metadata.requires("molop") or []

    assert any(requirement.lower().startswith("psutil") for requirement in requirements)


def test_max_jobs_environment_default_and_explicit_override(monkeypatch):
    monkeypatch.setenv(config_module.MAX_JOBS_ENV_VAR, "4")
    monkeypatch.setattr(config_module, "available_cpu_count", lambda: 12)

    environment_config = config_module.MolOPConfig()
    automatic_config = config_module.MolOPConfig(max_jobs=None)
    explicit_config = config_module.MolOPConfig(max_jobs=7)

    assert environment_config.max_jobs == 4
    assert environment_config.effective_max_jobs == 4
    assert automatic_config.max_jobs is None
    assert automatic_config.effective_max_jobs == 12
    assert explicit_config.effective_max_jobs == 7


def test_max_jobs_rejects_non_positive_values():

    with pytest.raises(ValidationError):
        config_module.MolOPConfig(max_jobs=0)

    config = config_module.MolOPConfig(max_jobs=2)
    with pytest.raises(ValidationError):
        config.max_jobs = 0


@pytest.mark.parametrize(
    "handler,flag,enable,disable",
    [
        ("stream_handler", "show_progress_bar", "verbose", "quiet"),
        ("file_handler", "log_to_file", "enable_file_logging", "disable_file_logging"),
    ],
    ids=["stream", "file"],
)
def test_log_handler_toggles_are_idempotent(tmp_path, handler, flag, enable, disable):
    logger = config_module.moloplogger
    config = config_module.MolOPConfig(log_file_path=str(tmp_path / "molop.log"))
    start, stop = getattr(config, enable), getattr(config, disable)
    stop()
    start()
    active = getattr(config_module, handler)
    assert active is not None
    start()
    assert getattr(config, flag) is True
    assert logger.handlers.count(active) == 1
    stop()
    stop()
    assert getattr(config, flag) is False
    assert active not in logger.handlers
