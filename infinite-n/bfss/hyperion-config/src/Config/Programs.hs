-- | The external programs of a site. A site's "Config" says where each one
-- is, and nothing else decides how it is started.
module Config.Programs
  ( Programs (..)
  ) where

import Hyperion.Program (Program)

data Programs = MkPrograms
  { highs  :: Program
    -- | It must read files in the format of SDPA (the option @-s@).
  , sdpb   :: Program
    -- | The @mpirun@ of the Open MPI that 'sdpb' was built with. It starts
    -- the 'sdpb' of a reduction as one process for each core that the
    -- reduction has. Without it, 'sdpb' runs there as one process.
  , mpirun :: Maybe Program
  }
