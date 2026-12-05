# Uses non-`public` names that only extensions are allowed to use.
module ExceptionScopeFixture

import ReverseDiff
import DiffEqBase: has_continuous_callback

track(x) = ReverseDiff.track(x)

end
