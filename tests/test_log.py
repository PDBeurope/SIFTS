from pdbe_sifts.base.log import logger


def test_log_messages_go_to_stderr_not_stdout(capfd):
    logger.warning("stderr-marker")

    out, err = capfd.readouterr()
    # stdout is left for command output, such as seq2seq's report
    assert "stderr-marker" in err
    assert "stderr-marker" not in out
