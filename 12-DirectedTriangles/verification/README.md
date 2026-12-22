# Directed triangle graphs

The programs use the Python 3.10 standard library. Vertices are numbered from zero. The letters T and C denote transitive and cyclic triangles, respectively.

Run the following examples in this directory.

~~~text
python -B tuza.py input_T.json
python -B tuza.py target_C.json
python -B verify.py
~~~

The first command tests perfectness and reports an odd obstruction when one exists. The second constructs a root of the specified graph or returns `null`. The last command checks the examples and small-order enumerations. The files `input_C.json` and `target_T.json` give the corresponding examples of the other type.
