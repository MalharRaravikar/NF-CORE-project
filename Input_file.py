import sys

groups = {}

# remaining args: name:s1,s2,s3 = a condition group
for arg in sys.argv[2:]:
    name, samples = arg.split(":")
    groups[name] = samples.split(",")

print(groups)