import numpy as np
import kp_to_point

np.set_printoptions(precision=5, suppress=True)

reffile: str = r'C:\_AK\py31311\KP_to_POINT\Data\data_ref.csv'
linefile: str = r'C:\_AK\py31311\KP_to_POINT\Data\data_line.csv'

# outfile: str = r'C:\_AK\py31311\KP_to_POINT\Data\out.csv'

refarr = np.genfromtxt(reffile, delimiter=',')
linearr = np.genfromtxt(linefile, delimiter=',')

out = kp_to_point.go(refarr, linearr)

# print(out)
# np.savetxt(outfile, out, fmt='%.4f', delimiter=",")

print('OK')

