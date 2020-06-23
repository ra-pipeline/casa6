##
## CASAtools source file (src/python/coercetype.py)
##
from __future__ import absolute_import
from .platform import str_encode
import sys
import os

class CasaCoerce:

    def __init__(self, *args, **kwargs):
        self.ctsys = None

    def set_ctsys(self, util_obj):
        self.ctsys = util_obj

    def to_list(self,value):
        if isinstance(value,str):
            return [ value ]
        try:
            i = iter(value)
            return list(value)
        except TypeError:
            return value

    def to_int(self,value):
        import numpy as np
        if isinstance(value,np.int32):
            return int(value)
        return value

    def to_float(self,value):
        import numpy as np
        if isinstance(value,int) or isinstance(value,np.int32) or isinstance(value,np.int64) or \
           isinstance(value,np.float64) or isinstance(value,np.float32):
            return float(value)
        return value

    def to_intvec(self,value):
        import numpy as np
        if isinstance(value,int) or isinstance(value,np.int32):
            return [int(value)]
        return value

    def to_floatvec(self,value):
        import numpy as np
        if type(value) in [float,int,np.int32,np.int64,np.float32,np.float64]:
            return [float(value)]
        if isinstance(value,list):
            if all( [ isinstance(v,float) or isinstance(v,np.float64) or isinstance(v,np.float32) or \
                      isinstance(v,int) or isinstance(v,np.int32) or isinstance(v,np.int64) for v in value]):
                return [float(v) for v in value]
        if isinstance(value,np.ndarray) and len(value.shape) <= 1:
            if value.dtype.type in [ np.float32, np.float64, np.int32, np.int64, int ]:
                return [float(v) for v in value]
        return value

    def to_boolvec(self,value):
        if isinstance(value,bool):
            return [value]
        return value

    def to_str(self,value):
        import numpy as np
        if isinstance(value,np.str_):
            return str(value)
        return value

    def to_strvec(self,value):
        if isinstance(value,str):
            return [value]
        return value

    def to_intarray(self,value):
        import numpy as np
        if isinstance(value,np.ndarray) and value.size == 0:
            return value.astype(np.integer)
        if isinstance(value,int) or isinstance(value,np.int32):
            return np.array([int(value)])
        result = np.array(value)
        if issubclass(result.dtype.type,np.integer):
            return result
        return value

    def to_floatarray(self,value):
        import numpy as np
        if isinstance(value,np.ndarray) and (value.size == 0 or issubclass(value.dtype.type,np.integer)):
            return value.astype(np.float)
        if type(value) in [float,int,np.int32,np.int64]:
            return np.array([float(value)])
        if isinstance(value,list):
            if all([isinstance(v,int) or isinstance(v,np.int32) or isinstance(v,np.int64) for v in value]):
                return np.array([float(v) for v in value])
        if isinstance(value,np.ndarray):
            if value.dtype.type in [ np.float32, np.float64, np.int32, np.int64, int ]:
                return value.astype(np.float64)
        result = np.array(value)
        if issubclass(result.dtype.type,np.float):
            return result
        if issubclass(result.dtype.type,np.integer):
            return result.astype(np.float)
        return value

    def to_strarray(self,value):
        import numpy as np
        if isinstance(value,str):
            return np.array([value])
        if isinstance(value,list):
            if all([isinstance(v,str) for v in value]):
                return np.array(value)
        return value

    def to_variant(self,value):
        import numpy as np
        if isinstance(value,np.int32):
            return int(value)
        if isinstance(value,np.int64):
            return float(value)
        if isinstance(value,np.float32) or isinstance(value,np.float64):
            return float(value)
        return value

    def expand_path(self,value):
        if not isinstance(value,str):
            return value
        if len(value) == 0 or value.startswith("/") or value.startswith("./") or value.startswith("../"):
            return value

        value = os.path.expanduser(value)

        if os.path.exists(value):
            return value

        if self.ctsys is None:
            sys.exit("configuration error in CasaCoerce.expand_path( )...")

        ###
        ### cerberus validation is not reentrant...
        ###
        return self.ctsys._swigobj.resolve(str_encode(value))

    def expand_pathvec(self,value):
        if not isinstance(value,list):
            return value
        if any([not isinstance(v,str) for v in value]):
            return value

        if all([len(v) == 0 or v.startswith("/") or v.startswith("./") or v.startswith("../") for v in value]):
            return value

        value = [ os.path.expanduser(v) for v in value ]

        if all([ os.path.exists(v) for v in value ]):
            return value

        if self.ctsys is None:
            sys.exit("configuration error in CasaCoerce.expand_pathvec( )...")

        ###
        ### cerberus validation is not reentrant...
        ###
        return [ self.ctsys._swigobj.resolve(str_encode(v)) for v in value ]

coerce = CasaCoerce( )

