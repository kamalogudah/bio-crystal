#!/bin/sh
# Writes the working directory and the value of BIO_COMMAND_TEST.
pwd -P
printf '%s' "${BIO_COMMAND_TEST-unset}"
