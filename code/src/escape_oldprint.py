# escape_oldprint.py -- NEW in the package (a filter, no computation): rewrites anat.py's line read "TOP a @theta t (1/theta x)" in the
# print of the earlier anat.py that wrote the stored anat/*.A.txt and *.B.txt ("TOP a @theta t" with t to six decimals). The two
# versions differ in this print only (the stored .C and .D files, written by the current version, compare without it).
import sys, re
for l in sys.stdin:
    sys.stdout.write(re.sub(r'@theta ([0-9.]+) \(1/theta [0-9.]+\)', lambda m: '@theta %.6f' % float(m[1]), l))
