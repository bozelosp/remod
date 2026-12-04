"""Pair the two specified arms on their original reconstruction."""
import json
import sys

request = json.load(sys.stdin)
a, b = request["parameters"]["first"], request["parameters"]["second"]
print(json.dumps({"arms": [a, b], "cells": {name: [arms[a], arms[b]]
                 for name, arms in request["data"].items()}}))
