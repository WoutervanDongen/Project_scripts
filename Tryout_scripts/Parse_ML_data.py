#!/bin/python3


import argparse
import os
import re
from pathlib import Path
import pandas as pd


input_path = "/trinity/csbdevel/wvdongen/Previous_data/Machine_learning/Machine_learning_Data_Robert.csv"

ml_pd = pd.read_csv(input_path)


print(ml_pd)