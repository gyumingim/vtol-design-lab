-- 리프트 모터가 도는 동안 앞 모터를 70 % 로 묶음 (ArduPilot Plane, SCR_ENABLE = 1). 아직 시뮬레이터로도 안 돌려 봄.
-- param:set 은 저장되지 않아서 다시 켜면 원래 값으로 돌아감. AUTO 전환은 TKOFF_THR_MAX = 70 이 따로 막음. MANUAL 은 THR_MAX 를 안 따름.
local LIFT_MAX, FW_MAX, last = 70, 100, -1
function update()
  local lift = quadplane:in_vtol_mode() or quadplane:in_assisted_flight()
  local want = lift and LIFT_MAX or FW_MAX
  if want ~= last and param:set('THR_MAX', want) then last = want end
  return update, 50
end
return update, 1000
