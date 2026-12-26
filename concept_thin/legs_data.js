// hoop.py 가 만듦
window.LEGS={
 "made": "2026-12-26T18:33:01",
 "script": "concept_thin/hoop.py",
 "note": "착지 기준 3.6 km/h 는 제안, 사용자 확인 전",
 "inputs": {
  "bar_x": [
   70.0,
   318.0
  ],
  "bar_z": [
   33.0,
   51.0
  ],
  "bar_y": 105.0,
  "foot": [
   [
    21.0,
    150.0,
    -174.0
   ],
   [
    394.0,
    150.0,
    -174.0
   ]
  ],
  "bar": [
   20.0,
   18.0
  ],
  "leg": [
   18.0,
   16.0
  ],
  "rod": [
   14.0,
   12.0
  ],
  "pre": 17.0,
  "k": 2.0,
  "stroke": 42.0,
  "fp": 138.0,
  "crush": 28.0,
  "ku": 20.0,
  "fric": 14.0,
  "fr_rel": 0.05,
  "foot_g": 26.0,
  "snag_N": 230.0,
  "rod_out": 74.0,
  "overlap": 35.0
 },
 "items": [
  {
   "n": "ㄷ자 가로관 Ø20/18 × 190 (앞)",
   "m": 17.6,
   "x": 70.0,
   "z": 33.0,
   "src": "계산",
   "kind": "calc",
   "grp": "다리"
  },
  {
   "n": "ㄷ자 꺾쇠 ×2 (앞)",
   "m": 52.0,
   "x": 70.0,
   "z": 28.0,
   "src": "계산: PLA 속 찬 Ø30, 물림 32+32",
   "kind": "est",
   "grp": "다리"
  },
  {
   "n": "ㄷ자 다리관 Ø18/16 × 113 ×2 (앞)",
   "m": 18.8,
   "x": 45.5,
   "z": -50.5,
   "src": "계산",
   "kind": "calc",
   "grp": "다리"
  },
  {
   "n": "ㄷ자 미끄럼 봉 Ø14/12 × 110 ×2 (앞)",
   "m": 13.9,
   "x": 21.0,
   "z": -119.0,
   "src": "계산",
   "kind": "calc",
   "grp": "다리"
  },
  {
   "n": "ㄷ자 스프링·부싱·PLA 토막·빠짐막이 핀 ×2 (앞)",
   "m": 38.0,
   "x": 45.5,
   "z": -70.5,
   "src": "계산 10 + 추정 9",
   "kind": "est",
   "grp": "다리"
  },
  {
   "n": "ㄷ자 고무 발 ×2 (앞)",
   "m": 12.0,
   "x": 21.0,
   "z": -166.0,
   "src": "추정",
   "kind": "est",
   "grp": "다리"
  },
  {
   "n": "ㄷ자 안장 ×2·나일론 M4 ×4 (앞)",
   "m": 40.0,
   "x": 70.0,
   "z": 43.0,
   "src": "추정: PLA",
   "kind": "est",
   "grp": "다리"
  },
  {
   "n": "ㄷ자 가로관 매끈한 덮개 (앞)",
   "m": 14.0,
   "x": 70.0,
   "z": 33.0,
   "src": "추정: PLA 0.8 mm",
   "kind": "est",
   "grp": "다리"
  },
  {
   "n": "ㄷ자 가로관 Ø20/18 × 190 (뒤)",
   "m": 17.6,
   "x": 318.0,
   "z": 51.0,
   "src": "계산",
   "kind": "calc",
   "grp": "다리"
  },
  {
   "n": "ㄷ자 꺾쇠 ×2 (뒤)",
   "m": 52.0,
   "x": 318.0,
   "z": 46.0,
   "src": "계산: PLA 속 찬 Ø30, 물림 32+32",
   "kind": "est",
   "grp": "다리"
  },
  {
   "n": "ㄷ자 다리관 Ø18/16 × 138 ×2 (뒤)",
   "m": 22.8,
   "x": 356.0,
   "z": -41.5,
   "src": "계산",
   "kind": "calc",
   "grp": "다리"
  },
  {
   "n": "ㄷ자 미끄럼 봉 Ø14/12 × 110 ×2 (뒤)",
   "m": 13.9,
   "x": 394.0,
   "z": -119.0,
   "src": "계산",
   "kind": "calc",
   "grp": "다리"
  },
  {
   "n": "ㄷ자 스프링·부싱·PLA 토막·빠짐막이 핀 ×2 (뒤)",
   "m": 38.0,
   "x": 356.0,
   "z": -61.5,
   "src": "계산 10 + 추정 9",
   "kind": "est",
   "grp": "다리"
  },
  {
   "n": "ㄷ자 고무 발 ×2 (뒤)",
   "m": 12.0,
   "x": 394.0,
   "z": -166.0,
   "src": "추정",
   "kind": "est",
   "grp": "다리"
  },
  {
   "n": "ㄷ자 안장 ×2·나일론 M4 ×4 (뒤)",
   "m": 40.0,
   "x": 318.0,
   "z": 61.0,
   "src": "추정: PLA",
   "kind": "est",
   "grp": "다리"
  },
  {
   "n": "ㄷ자 가로관 매끈한 덮개 (뒤)",
   "m": 14.0,
   "x": 318.0,
   "z": 51.0,
   "src": "추정: PLA 0.8 mm",
   "kind": "est",
   "grp": "다리"
  }
 ],
 "result": {
  "mass": 6852,
  "reserve": 428,
  "cg": [
   227.7,
   66.4
  ],
  "sm08": 8.3,
  "sm09": 10.7,
  "sm08_flex": 7.5,
  "hover_front_pct": 47.6,
  "legs_g": 417
 },
 "cases": [
  {
   "case": "3.6 km/h, 3도까지",
   "n": 972,
   "g": 6.0,
   "foot_N": 159,
   "foot_h_N": 77,
   "hoop_x_N": 126,
   "stroke": 43.0,
   "crushed": 0.9,
   "n_crushed": 2,
   "frame_sf": 2.1,
   "frame_part": "앞 스파 가운데 (겹관)",
   "frame": {
    "꼬리관 뿌리 (속관 있음)": {
     "sf": 6.1,
     "Nm": 32.6
    },
    "꼬리관 x 460 (속관 끝)": {
     "sf": 4.5,
     "Nm": 24.8
    },
    "붐 앞 허브 끝": {
     "sf": 7.5,
     "Nm": 11.6
    },
    "붐 뒤 허브 끝": {
     "sf": 9.2,
     "Nm": 9.4
    },
    "앞 스파 가운데 (겹관)": {
     "sf": 2.1,
     "Nm": 72.6
    },
    "바깥 스파 y 451": {
     "sf": 3.3,
     "Nm": 10.0
    },
    "뿌리 뒤 핀": {
     "sf": 11.4,
     "Nm": 3.5
    },
    "V 판 뿌리 관 Ø10/8": {
     "sf": 6.0,
     "Nm": 1.9
    },
    "접이 관절": {
     "sf": 4.7,
     "Nm": 5.8
    },
    "앞 스파 y 160 (심관 끝)": {
     "sf": 2.8,
     "Nm": 48.9
    },
    "앞 스파 y 300 (두 겹)": {
     "sf": 5.1,
     "Nm": 26.7
    },
    "앞 스파 y 371 (바깥 스파 몫 뺌)": {
     "sf": 10.8,
     "Nm": 12.8
    },
    "카본 옆판 창·홈 x 172": {
     "sf": 2.8,
     "Nm": 44.0
    },
    "카본 옆판 스파 구멍 x 207": {
     "sf": 8.3,
     "Nm": 48.2
    },
    "카본 옆판 스파 뒤 x 219": {
     "sf": 10.0,
     "Nm": 43.8
    }
   },
   "prop_mm": 35,
   "tail_mm": 67,
   "belly_mm": 172,
   "leg_Nm": 19.0,
   "bar_Nm": 25.6,
   "rod_Nm": 3.9,
   "touch": 0,
   "basis": "proposal"
  },
  {
   "case": "3.6 km/h, 5도 앞뒤+옆 (참고)",
   "n": 432,
   "g": 6.4,
   "foot_N": 228,
   "foot_h_N": 112,
   "hoop_x_N": 160,
   "stroke": 49.0,
   "crushed": 6.9,
   "n_crushed": 37,
   "frame_sf": 2.3,
   "frame_part": "앞 스파 가운데 (겹관)",
   "frame": {
    "꼬리관 뿌리 (속관 있음)": {
     "sf": 5.8,
     "Nm": 34.2
    },
    "꼬리관 x 460 (속관 끝)": {
     "sf": 4.2,
     "Nm": 26.1
    },
    "붐 앞 허브 끝": {
     "sf": 8.8,
     "Nm": 9.9
    },
    "붐 뒤 허브 끝": {
     "sf": 9.5,
     "Nm": 9.2
    },
    "앞 스파 가운데 (겹관)": {
     "sf": 2.3,
     "Nm": 66.4
    },
    "바깥 스파 y 451": {
     "sf": 3.3,
     "Nm": 10.1
    },
    "뿌리 뒤 핀": {
     "sf": 8.5,
     "Nm": 4.7
    },
    "V 판 뿌리 관 Ø10/8": {
     "sf": 6.3,
     "Nm": 1.8
    },
    "접이 관절": {
     "sf": 5.3,
     "Nm": 5.1
    },
    "앞 스파 y 160 (심관 끝)": {
     "sf": 3.0,
     "Nm": 45.1
    },
    "앞 스파 y 300 (두 겹)": {
     "sf": 5.4,
     "Nm": 25.0
    },
    "앞 스파 y 371 (바깥 스파 몫 뺌)": {
     "sf": 11.2,
     "Nm": 12.3
    },
    "카본 옆판 창·홈 x 172": {
     "sf": 3.4,
     "Nm": 37.1
    },
    "카본 옆판 스파 구멍 x 207": {
     "sf": 10.0,
     "Nm": 39.9
    },
    "카본 옆판 스파 뒤 x 219": {
     "sf": 12.2,
     "Nm": 35.8
    }
   },
   "prop_mm": 32,
   "tail_mm": 57,
   "belly_mm": 171,
   "leg_Nm": 20.7,
   "bar_Nm": 32.2,
   "rod_Nm": 4.4,
   "touch": 0,
   "basis": "ref"
  },
  {
   "case": "3.6 km/h, 마찰 0.6~0.8 (참고)",
   "n": 864,
   "g": 6.8,
   "foot_N": 228,
   "foot_h_N": 121,
   "hoop_x_N": 206,
   "stroke": 48.9,
   "crushed": 6.8,
   "n_crushed": 31,
   "frame_sf": 1.6,
   "frame_part": "앞 스파 가운데 (겹관)",
   "frame": {
    "꼬리관 뿌리 (속관 있음)": {
     "sf": 3.6,
     "Nm": 55.3
    },
    "꼬리관 x 460 (속관 끝)": {
     "sf": 2.6,
     "Nm": 42.1
    },
    "붐 앞 허브 끝": {
     "sf": 6.0,
     "Nm": 14.5
    },
    "붐 뒤 허브 끝": {
     "sf": 7.7,
     "Nm": 11.2
    },
    "앞 스파 가운데 (겹관)": {
     "sf": 1.6,
     "Nm": 93.8
    },
    "바깥 스파 y 451": {
     "sf": 2.4,
     "Nm": 14.0
    },
    "뿌리 뒤 핀": {
     "sf": 5.6,
     "Nm": 7.2
    },
    "V 판 뿌리 관 Ø10/8": {
     "sf": 4.2,
     "Nm": 2.7
    },
    "접이 관절": {
     "sf": 3.7,
     "Nm": 7.3
    },
    "앞 스파 y 160 (심관 끝)": {
     "sf": 2.1,
     "Nm": 64.1
    },
    "앞 스파 y 300 (두 겹)": {
     "sf": 3.8,
     "Nm": 35.9
    },
    "앞 스파 y 371 (바깥 스파 몫 뺌)": {
     "sf": 7.6,
     "Nm": 18.2
    },
    "카본 옆판 창·홈 x 172": {
     "sf": 1.9,
     "Nm": 65.0
    },
    "카본 옆판 스파 구멍 x 207": {
     "sf": 5.9,
     "Nm": 67.6
    },
    "카본 옆판 스파 뒤 x 219": {
     "sf": 7.2,
     "Nm": 60.9
    }
   },
   "prop_mm": 24,
   "tail_mm": 76,
   "belly_mm": 170,
   "leg_Nm": 25.0,
   "bar_Nm": 32.4,
   "rod_Nm": 6.5,
   "touch": 0,
   "basis": "ref"
  },
  {
   "case": "5.4 km/h, 3도까지 (참고)",
   "n": 972,
   "g": 9.5,
   "foot_N": 231,
   "foot_h_N": 117,
   "hoop_x_N": 188,
   "stroke": 59.8,
   "crushed": 17.7,
   "n_crushed": 192,
   "frame_sf": 1.7,
   "frame_part": "앞 스파 가운데 (겹관)",
   "frame": {
    "꼬리관 뿌리 (속관 있음)": {
     "sf": 4.0,
     "Nm": 49.6
    },
    "꼬리관 x 460 (속관 끝)": {
     "sf": 2.9,
     "Nm": 37.8
    },
    "붐 앞 허브 끝": {
     "sf": 4.7,
     "Nm": 18.5
    },
    "붐 뒤 허브 끝": {
     "sf": 5.9,
     "Nm": 14.7
    },
    "앞 스파 가운데 (겹관)": {
     "sf": 1.7,
     "Nm": 89.5
    },
    "바깥 스파 y 451": {
     "sf": 2.2,
     "Nm": 15.0
    },
    "뿌리 뒤 핀": {
     "sf": 6.4,
     "Nm": 6.2
    },
    "V 판 뿌리 관 Ø10/8": {
     "sf": 4.1,
     "Nm": 2.8
    },
    "접이 관절": {
     "sf": 2.9,
     "Nm": 9.2
    },
    "앞 스파 y 160 (심관 끝)": {
     "sf": 2.3,
     "Nm": 60.3
    },
    "앞 스파 y 300 (두 겹)": {
     "sf": 4.1,
     "Nm": 32.9
    },
    "앞 스파 y 371 (바깥 스파 몫 뺌)": {
     "sf": 7.9,
     "Nm": 17.3
    },
    "카본 옆판 창·홈 x 172": {
     "sf": 2.4,
     "Nm": 51.8
    },
    "카본 옆판 스파 구멍 x 207": {
     "sf": 6.9,
     "Nm": 57.8
    },
    "카본 옆판 스파 뒤 x 219": {
     "sf": 8.4,
     "Nm": 51.8
    }
   },
   "prop_mm": 18,
   "tail_mm": 52,
   "belly_mm": 158,
   "leg_Nm": 28.7,
   "bar_Nm": 42.5,
   "rod_Nm": 4.5,
   "touch": 0,
   "basis": "ref"
  },
  {
   "case": "7.2 km/h, 3도까지 (토막이 찌그러짐)",
   "n": 972,
   "g": 13.6,
   "foot_N": 384,
   "foot_h_N": 125,
   "hoop_x_N": 230,
   "stroke": 71.0,
   "crushed": 28.0,
   "n_crushed": 243,
   "frame_sf": 1.3,
   "frame_part": "앞 스파 가운데 (겹관)",
   "frame": {
    "꼬리관 뿌리 (속관 있음)": {
     "sf": 2.7,
     "Nm": 73.3
    },
    "꼬리관 x 460 (속관 끝)": {
     "sf": 2.0,
     "Nm": 54.3
    },
    "붐 앞 허브 끝": {
     "sf": 3.9,
     "Nm": 22.3
    },
    "붐 뒤 허브 끝": {
     "sf": 4.8,
     "Nm": 18.1
    },
    "앞 스파 가운데 (겹관)": {
     "sf": 1.3,
     "Nm": 113.7
    },
    "바깥 스파 y 451": {
     "sf": 1.5,
     "Nm": 21.9
    },
    "뿌리 뒤 핀": {
     "sf": 4.4,
     "Nm": 9.0
    },
    "V 판 뿌리 관 Ø10/8": {
     "sf": 2.6,
     "Nm": 4.5
    },
    "접이 관절": {
     "sf": 2.4,
     "Nm": 11.4
    },
    "앞 스파 y 160 (심관 끝)": {
     "sf": 1.7,
     "Nm": 81.6
    },
    "앞 스파 y 300 (두 겹)": {
     "sf": 3.0,
     "Nm": 44.7
    },
    "앞 스파 y 371 (바깥 스파 몫 뺌)": {
     "sf": 5.4,
     "Nm": 25.3
    },
    "카본 옆판 창·홈 x 172": {
     "sf": 1.8,
     "Nm": 71.3
    },
    "카본 옆판 스파 구멍 x 207": {
     "sf": 5.0,
     "Nm": 79.4
    },
    "카본 옆판 스파 뒤 x 219": {
     "sf": 6.1,
     "Nm": 71.3
    }
   },
   "prop_mm": 0,
   "tail_mm": 28,
   "belly_mm": 143,
   "leg_Nm": 34.5,
   "bar_Nm": 49.4,
   "rod_Nm": 4.5,
   "touch": 0,
   "basis": "break"
  },
  {
   "case": "발 하나가 걸림 1~2 m/s (안장 나사가 끊김, 참고)",
   "n": 64,
   "g": 6.7,
   "foot_N": 121,
   "foot_h_N": 279,
   "hoop_x_N": 284,
   "stroke": 37.9,
   "crushed": 0.0,
   "n_crushed": 0,
   "frame_sf": 1.2,
   "frame_part": "카본 옆판 창·홈 x 172",
   "frame": {
    "꼬리관 뿌리 (속관 있음)": {
     "sf": 3.3,
     "Nm": 60.5
    },
    "꼬리관 x 460 (속관 끝)": {
     "sf": 2.4,
     "Nm": 46.0
    },
    "붐 앞 허브 끝": {
     "sf": 5.4,
     "Nm": 16.0
    },
    "붐 뒤 허브 끝": {
     "sf": 6.5,
     "Nm": 13.4
    },
    "앞 스파 가운데 (겹관)": {
     "sf": 1.5,
     "Nm": 104.6
    },
    "바깥 스파 y 451": {
     "sf": 2.1,
     "Nm": 15.9
    },
    "뿌리 뒤 핀": {
     "sf": 5.1,
     "Nm": 7.8
    },
    "V 판 뿌리 관 Ø10/8": {
     "sf": 3.3,
     "Nm": 3.5
    },
    "접이 관절": {
     "sf": 3.4,
     "Nm": 7.9
    },
    "앞 스파 y 160 (심관 끝)": {
     "sf": 1.9,
     "Nm": 72.3
    },
    "앞 스파 y 300 (두 겹)": {
     "sf": 3.2,
     "Nm": 42.3
    },
    "앞 스파 y 371 (바깥 스파 몫 뺌)": {
     "sf": 6.2,
     "Nm": 22.1
    },
    "카본 옆판 창·홈 x 172": {
     "sf": 1.2,
     "Nm": 100.3
    },
    "카본 옆판 스파 구멍 x 207": {
     "sf": 4.0,
     "Nm": 99.9
    },
    "카본 옆판 스파 뒤 x 219": {
     "sf": 4.9,
     "Nm": 88.3
    }
   },
   "prop_mm": 29,
   "tail_mm": 35,
   "belly_mm": 176,
   "leg_Nm": 67.4,
   "bar_Nm": 73.6,
   "rod_Nm": 21.2,
   "touch": 0,
   "basis": "snag"
  }
 ],
 "sweep": [
  {
   "ms": 1.0,
   "kmh": 3.6,
   "crushed": [
    0.0,
    0.0,
    0.0
   ],
   "frame_sf": [
    2.6,
    2.6,
    2.6
   ],
   "prop": [
    38,
    38,
    38
   ],
   "g": [
    5.4,
    5.4,
    5.4
   ]
  },
  {
   "ms": 1.1,
   "kmh": 4.0,
   "crushed": [
    1.2,
    0.4,
    0.0
   ],
   "frame_sf": [
    2.5,
    2.5,
    2.5
   ],
   "prop": [
    35,
    35,
    35
   ],
   "g": [
    5.7,
    5.7,
    5.7
   ]
  },
  {
   "ms": 1.2,
   "kmh": 4.3,
   "crushed": [
    4.4,
    3.1,
    2.1
   ],
   "frame_sf": [
    2.4,
    2.4,
    2.4
   ],
   "prop": [
    32,
    32,
    32
   ],
   "g": [
    6.2,
    6.6,
    6.8
   ]
  },
  {
   "ms": 1.3,
   "kmh": 4.7,
   "crushed": [
    7.8,
    6.1,
    4.7
   ],
   "frame_sf": [
    2.3,
    2.3,
    2.3
   ],
   "prop": [
    28,
    29,
    30
   ],
   "g": [
    6.4,
    6.9,
    7.3
   ]
  },
  {
   "ms": 1.4,
   "kmh": 5.0,
   "crushed": [
    11.2,
    9.1,
    7.3
   ],
   "frame_sf": [
    2.2,
    2.2,
    2.0
   ],
   "prop": [
    25,
    26,
    26
   ],
   "g": [
    6.8,
    7.5,
    8.1
   ]
  },
  {
   "ms": 1.5,
   "kmh": 5.4,
   "crushed": [
    14.7,
    12.3,
    10.2
   ],
   "frame_sf": [
    2.2,
    2.2,
    1.9
   ],
   "prop": [
    21,
    23,
    25
   ],
   "g": [
    7.2,
    8.0,
    8.9
   ]
  },
  {
   "ms": 1.6,
   "kmh": 5.8,
   "crushed": [
    18.3,
    15.2,
    12.9
   ],
   "frame_sf": [
    2.1,
    2.1,
    1.9
   ],
   "prop": [
    18,
    20,
    22
   ],
   "g": [
    7.3,
    8.3,
    9.1
   ]
  },
  {
   "ms": 1.8,
   "kmh": 6.5,
   "crushed": [
    26.0,
    21.6,
    18.3
   ],
   "frame_sf": [
    1.9,
    1.9,
    1.6
   ],
   "prop": [
    10,
    14,
    17
   ],
   "g": [
    8.0,
    9.5,
    10.7
   ]
  },
  {
   "ms": 2.0,
   "kmh": 7.2,
   "crushed": [
    28.0,
    28.0,
    24.4
   ],
   "frame_sf": [
    1.6,
    1.7,
    1.5
   ],
   "prop": [
    2,
    7,
    11
   ],
   "g": [
    8.7,
    10.1,
    11.5
   ]
  },
  {
   "ms": 2.2,
   "kmh": 7.9,
   "crushed": [
    28.0,
    28.0,
    28.0
   ],
   "frame_sf": [
    1.1,
    1.5,
    1.4
   ],
   "prop": [
    0,
    1,
    5
   ],
   "g": [
    12.1,
    11.0,
    12.1
   ]
  },
  {
   "ms": 2.4,
   "kmh": 8.6,
   "crushed": [
    28.0,
    28.0,
    28.0
   ],
   "frame_sf": [
    0.8,
    1.0,
    1.3
   ],
   "prop": [
    0,
    0,
    0
   ],
   "g": [
    15.7,
    14.3,
    13.5
   ]
  }
 ],
 "first_ms": 1.1,
 "level_first_kmh": 6.1,
 "level": [
  {
   "ms": 1.0,
   "crushed": 0.0
  },
  {
   "ms": 1.1,
   "crushed": 0.0
  },
  {
   "ms": 1.2,
   "crushed": 0.0
  },
  {
   "ms": 1.3,
   "crushed": 0.0
  },
  {
   "ms": 1.4,
   "crushed": 0.0
  },
  {
   "ms": 1.5,
   "crushed": 0.0
  },
  {
   "ms": 1.6,
   "crushed": 0.0
  },
  {
   "ms": 1.7,
   "crushed": 0.2
  },
  {
   "ms": 1.8,
   "crushed": 2.5
  },
  {
   "ms": 1.9,
   "crushed": 4.7
  },
  {
   "ms": 2.0,
   "crushed": 7.2
  }
 ],
 "slide": {
  "vxneg_next": {
   "ms": 2.5,
   "n": 2,
   "of": 12,
   "where": [
    "앞 프롭"
   ]
  },
  "vxneg": 2.0,
  "vxpos_next": {
   "ms": 1.5,
   "n": 4,
   "of": 12,
   "where": [
    "꼬리"
   ]
  },
  "vxpos": 1.0,
  "vyneg_next": {
   "ms": 1.5,
   "n": 3,
   "of": 12,
   "where": [
    "날개 끝"
   ]
  },
  "vyneg": 1.0,
  "vypos_next": {
   "ms": 1.0,
   "n": 6,
   "of": 12,
   "where": [
    "날개 끝"
   ]
  },
  "vypos": 0.5
 },
 "legs": [
  {
   "part": "가로관 Ø20/18 (안장 옆)",
   "sf": 2.1,
   "sf72": 1.1,
   "need": 2.0
  },
  {
   "part": "다리관 Ø18/16 (꺾쇠 끝)",
   "sf": 2.3,
   "sf72": 1.2,
   "need": 2.0
  },
  {
   "part": "미끄럼 봉 Ø14/12",
   "sf": 6.4,
   "sf72": 5.5,
   "need": 2.0
  },
  {
   "part": "꺾쇠 PLA 속 찬 Ø30",
   "sf": 2.2,
   "sf72": 1.2,
   "need": 1.7
  },
  {
   "part": "안장 나일론 M4 (둘이 당겨짐, 하나 510 N 가정)",
   "sf": 1.8,
   "sf72": 1.0,
   "need": 1.5
  },
  {
   "part": "PLA 토막이 안 찌그러짐 (스프링 끝까지 힘 ÷ 토막 힘 -20 %)",
   "sf": 1.1,
   "sf72": 0,
   "need": 1.0
  }
 ],
 "fly": {
  "bare": {
   "legs_N": 4.5,
   "drag_N": 11.3,
   "climb": 3.5,
   "vmax": 92,
   "amp70": 16.6
  },
  "cover": {
   "legs_N": 2.6,
   "drag_N": 9.4,
   "climb": 4.0,
   "vmax": 98,
   "amp70": 13.7
  },
  "prop12": [
   {
    "prop": "12x6E",
    "kmh": 70,
    "rpm": 9843,
    "thrust_N": 13.5,
    "amp_full": 20.1,
    "drag_fair": 8.5,
    "climb_fair": 1.4,
    "amp_level_fair": 13.2,
    "drag_bare": 9.1,
    "climb_bare": 1.2,
    "amp_level_bare": 14.1
   }
  ],
  "prop13": [
   {
    "prop": "13x8E",
    "kmh": 70,
    "rpm": 9178,
    "thrust_N": 23.3,
    "amp_full": 36.7,
    "drag_fair": 8.5,
    "climb_fair": 4.2,
    "amp_level_fair": 12.3,
    "drag_bare": 9.1,
    "climb_bare": 4.0,
    "amp_level_bare": 13.2
   }
  ]
 },
 "check": {
  "energy_err_pct": 0.31,
  "friction_ratio": [
   1.0,
   1.0
  ],
  "impulse": {
   "Ns": 16.98,
   "expected": 16.96
  }
 },
 "spring": {
  "d": 1.6,
  "D": 13.4,
  "n": 13.4,
  "MPa": 984
 },
 "glass": {
  "result": {
   "mass": 7054,
   "est_pct": 38,
   "cg": [
    223.4,
    56.0
   ],
   "motor_mid": 207.5,
   "mid_offset": -15.9,
   "hover_front_pct": 48.1,
   "hover_front_g": 1696,
   "hover_rear_g": 1831,
   "np": 254.6,
   "np_detail": {
    "np_avl": 263.783,
    "np_wing": 200.6224,
    "np_eta09": 258.0233,
    "CLa": 5.1804,
    "CLa_w": 4.6783,
    "Cma": -0.8583,
    "Cma_w": 0.4375,
    "Cnb": 0.0707,
    "Clb": -0.0594
   },
   "sm": 12.8,
   "margin": {
    "eta08": 10.4,
    "eta09": 12.8,
    "eta10": 15.2,
    "flex_loss_pct": {
     "69": 2.0,
     "100": 4.2
    },
    "eta09_flex100": 11.9,
    "eta08_flex100": 9.6
   },
   "errors10": [
    {
     "battery": -0.1,
     "skin": -0.1,
     "mass": 6813,
     "cg": 224.7,
     "sm": 12.3
    },
    {
     "battery": -0.1,
     "skin": 0,
     "mass": 6992,
     "cg": 224.8,
     "sm": 12.2
    },
    {
     "battery": -0.1,
     "skin": 0.1,
     "mass": 7172,
     "cg": 224.9,
     "sm": 12.2
    },
    {
     "battery": 0,
     "skin": -0.1,
     "mass": 6874,
     "cg": 223.3,
     "sm": 12.9
    },
    {
     "battery": 0,
     "skin": 0,
     "mass": 7054,
     "cg": 223.4,
     "sm": 12.8
    },
    {
     "battery": 0,
     "skin": 0.1,
     "mass": 7234,
     "cg": 223.5,
     "sm": 12.8
    },
    {
     "battery": 0.1,
     "skin": -0.1,
     "mass": 6936,
     "cg": 221.9,
     "sm": 13.4
    },
    {
     "battery": 0.1,
     "skin": 0,
     "mass": 7116,
     "cg": 222.0,
     "sm": 13.4
    },
    {
     "battery": 0.1,
     "skin": 0.1,
     "mass": 7296,
     "cg": 222.2,
     "sm": 13.3
    }
   ],
   "mc_cg": [
    220.5,
    223.4,
    226.4
   ],
   "mc_sm": [
    11.6,
    12.8,
    14.0
   ],
   "mc_mass": [
    6851,
    7250
   ],
   "reserve_to_max_g": 226,
   "wing_loading_g_dm2": 162.9,
   "stall_kmh": 53.1,
   "cruise_kmh": 69.0,
   "trim": [
    {
     "kmh": 69,
     "CL": 0.71,
     "alpha": 6.0,
     "elevon": -2.2
    },
    {
     "kmh": 80,
     "CL": 0.53,
     "alpha": 3.8,
     "elevon": -0.9
    },
    {
     "kmh": 95,
     "CL": 0.37,
     "alpha": 2.0,
     "elevon": 0.2
    }
   ]
  },
  "by": [
   {
    "case": "착지 7.2 km/h, 수평",
    "judged": 1,
    "n": 27,
    "g": 5.4,
    "stroke": 167,
    "sf": 2.5,
    "glass_MPa": 391,
    "glass_sf": 2.0,
    "glass_sf_low": 1.46,
    "tail_noslide_mm": 98,
    "sleeve_MPa": 67,
    "shear_MPa": 29.1,
    "glue_MPa": 20.8,
    "root_Nm": 39.1,
    "root_side_Nm": 30.3,
    "foot_h_N": 122,
    "foot_N": 126,
    "prop_mm": 58,
    "prop_slide_mm": 22,
    "tail_mm": -1,
    "belly_mm": 164,
    "rear_block_Nm": [
     8,
     36,
     15
    ],
    "front_block_Nm": [
     13,
     23,
     7
    ],
    "touch": 4,
    "snapped": 0
   },
   {
    "case": "착지 7.2 km/h, 3도",
    "judged": 1,
    "n": 216,
    "g": 5.8,
    "stroke": 191,
    "sf": 2.5,
    "glass_MPa": 443,
    "glass_sf": 1.77,
    "glass_sf_low": 1.29,
    "tail_noslide_mm": 73,
    "sleeve_MPa": 80,
    "shear_MPa": 34.3,
    "glue_MPa": 24.6,
    "root_Nm": 44.5,
    "root_side_Nm": 32.1,
    "foot_h_N": 183,
    "foot_N": 146,
    "prop_mm": 48,
    "prop_slide_mm": 15,
    "tail_mm": -1,
    "belly_mm": 156,
    "rear_block_Nm": [
     15,
     40,
     17
    ],
    "front_block_Nm": [
     28,
     25,
     12
    ],
    "touch": 37,
    "snapped": 0
   },
   {
    "case": "착지 7.2 km/h, 3도, 미끄럼 한계 안",
    "judged": 1,
    "n": 216,
    "g": 5.8,
    "stroke": 171,
    "sf": 2.9,
    "glass_MPa": 412,
    "glass_sf": 1.9,
    "glass_sf_low": 1.38,
    "tail_noslide_mm": 95,
    "sleeve_MPa": 49,
    "shear_MPa": 21.7,
    "glue_MPa": 15.1,
    "root_Nm": 42.6,
    "root_side_Nm": 20.3,
    "foot_h_N": 133,
    "foot_N": 145,
    "prop_mm": 53,
    "prop_slide_mm": 24,
    "tail_mm": 21,
    "belly_mm": 160,
    "rear_block_Nm": [
     15,
     39,
     17
    ],
    "front_block_Nm": [
     22,
     20,
     10
    ],
    "touch": 0,
    "snapped": 0
   },
   {
    "case": "착지 7.2 km/h, 5도 앞뒤+옆 (참고)",
    "judged": 0,
    "n": 108,
    "g": 7.3,
    "stroke": 205,
    "sf": 2.2,
    "glass_MPa": 473,
    "glass_sf": 1.65,
    "glass_sf_low": 1.21,
    "tail_noslide_mm": 59,
    "sleeve_MPa": 85,
    "shear_MPa": 36.7,
    "glue_MPa": 26.3,
    "root_Nm": 47.8,
    "root_side_Nm": 31.3,
    "foot_h_N": 235,
    "foot_N": 159,
    "prop_mm": 41,
    "prop_slide_mm": 12,
    "tail_mm": -1,
    "belly_mm": 153,
    "rear_block_Nm": [
     21,
     40,
     22
    ],
    "front_block_Nm": [
     36,
     22,
     26
    ],
    "touch": 18,
    "snapped": 0
   },
   {
    "case": "마찰 0.6~0.8, 3도까지 (참고)",
    "judged": 0,
    "n": 216,
    "g": 7.8,
    "stroke": 192,
    "sf": 1.8,
    "glass_MPa": 492,
    "glass_sf": 1.59,
    "glass_sf_low": 1.16,
    "tail_noslide_mm": 92,
    "sleeve_MPa": 96,
    "shear_MPa": 41.7,
    "glue_MPa": 29.8,
    "root_Nm": 46.6,
    "root_side_Nm": 40.7,
    "foot_h_N": 237,
    "foot_N": 244,
    "prop_mm": 52,
    "prop_slide_mm": 0,
    "tail_mm": -2,
    "belly_mm": 152,
    "rear_block_Nm": [
     24,
     41,
     30
    ],
    "front_block_Nm": [
     37,
     43,
     28
    ],
    "touch": 63,
    "snapped": 0
   },
   {
    "case": "발 하나가 걸림 1~3 m/s, 신발 나사가 끊김 (참고)",
    "judged": 0,
    "n": 32,
    "g": 9.1,
    "stroke": 165,
    "sf": 1.6,
    "glass_MPa": 461,
    "glass_sf": 1.7,
    "glass_sf_low": 1.24,
    "tail_noslide_mm": 81,
    "sleeve_MPa": 66,
    "shear_MPa": 28.9,
    "glue_MPa": 20.5,
    "root_Nm": 49.8,
    "root_side_Nm": 46.7,
    "foot_h_N": 341,
    "foot_N": 355,
    "prop_mm": 62,
    "prop_slide_mm": 0,
    "tail_mm": 0,
    "belly_mm": 153,
    "rear_block_Nm": [
     15,
     46,
     42
    ],
    "front_block_Nm": [
     18,
     32,
     27
    ],
    "touch": 6,
    "snapped": 25
   },
   {
    "case": "발 하나가 걸림 1~3 m/s, 안 끊기면 (비교)",
    "judged": 0,
    "n": 32,
    "g": 26.2,
    "stroke": 165,
    "sf": 0.3,
    "glass_MPa": 620,
    "glass_sf": 1.26,
    "glass_sf_low": 0.92,
    "tail_noslide_mm": -1,
    "sleeve_MPa": 125,
    "shear_MPa": 56.5,
    "glue_MPa": 38.8,
    "root_Nm": 49.8,
    "root_side_Nm": 188.4,
    "foot_h_N": 1401,
    "foot_N": 1183,
    "prop_mm": 62,
    "prop_slide_mm": 0,
    "tail_mm": -1,
    "belly_mm": 153,
    "rear_block_Nm": [
     60,
     92,
     139
    ],
    "front_block_Nm": [
     48,
     178,
     162
    ],
    "touch": 6,
    "snapped": 0
   }
  ],
  "slide": {
   "vxneg": 2.0,
   "vxpos": 1.0,
   "vyneg": 3.0,
   "vypos": 1.0,
   "still_ok": true
  },
  "legs_g": 689
 },
 "spring_legs": {
  "source": "61eea52 layout.json",
  "made": "2026-12-26T16:14:54",
  "foot": [
   60.0,
   376.0
  ],
  "foot_y": 419.0,
  "foot_z": -242.0,
  "leg": {
   "F0": 50.0,
   "k": 0.9025,
   "stroke": 128.0,
   "soft_from": 118.0,
   "soft_k": 20.0,
   "ring": 16.0,
   "mu": 0.1
  },
  "legs_g": 620,
  "result": {
   "mass": 7150,
   "est_pct": 43,
   "cg": [
    228.7,
    63.4
   ],
   "motor_mid": 207.5,
   "mid_offset": -21.2,
   "hover_front_pct": 47.5,
   "hover_front_g": 1697,
   "hover_rear_g": 1878,
   "np": 254.0,
   "np_detail": {
    "np_avl": 263.2012,
    "np_wing": 199.9816,
    "np_eta09": 257.4361,
    "CLa": 5.1804,
    "CLa_w": 4.6783,
    "Cma": -0.7337,
    "Cma_w": 0.5511,
    "Cnb": 0.0701,
    "Clb": -0.0587
   },
   "sm": 10.4,
   "margin": {
    "eta08": 8.0,
    "eta09": 10.4,
    "eta10": 12.8,
    "flex_loss_pct": {
     "69": 2.0,
     "100": 4.2
    },
    "eta09_flex100": 9.5,
    "eta08_flex100": 7.2
   },
   "errors10": [
    {
     "battery": -0.1,
     "skin": -0.1,
     "mass": 6905,
     "cg": 230.1,
     "sm": 9.8
    },
    {
     "battery": -0.1,
     "skin": 0,
     "mass": 7089,
     "cg": 230.1,
     "sm": 9.8
    },
    {
     "battery": -0.1,
     "skin": 0.1,
     "mass": 7272,
     "cg": 230.1,
     "sm": 9.8
    },
    {
     "battery": 0,
     "skin": -0.1,
     "mass": 6967,
     "cg": 228.7,
     "sm": 10.4
    },
    {
     "battery": 0,
     "skin": 0,
     "mass": 7150,
     "cg": 228.7,
     "sm": 10.4
    },
    {
     "battery": 0,
     "skin": 0.1,
     "mass": 7334,
     "cg": 228.7,
     "sm": 10.4
    },
    {
     "battery": 0.1,
     "skin": -0.1,
     "mass": 7028,
     "cg": 227.2,
     "sm": 11.0
    },
    {
     "battery": 0.1,
     "skin": 0,
     "mass": 7212,
     "cg": 227.3,
     "sm": 11.0
    },
    {
     "battery": 0.1,
     "skin": 0.1,
     "mass": 7396,
     "cg": 227.3,
     "sm": 11.0
    }
   ],
   "mc_cg": [
    225.7,
    228.7,
    231.8
   ],
   "mc_sm": [
    9.1,
    10.4,
    11.6
   ],
   "mc_mass": [
    6945,
    7356
   ],
   "reserve_to_max_g": 130,
   "wing_loading_g_dm2": 165.1,
   "stall_kmh": 53.4,
   "cruise_kmh": 69.5,
   "trim": [
    {
     "kmh": 69,
     "CL": 0.71,
     "alpha": 5.9,
     "elevon": -1.4
    },
    {
     "kmh": 80,
     "CL": 0.54,
     "alpha": 3.8,
     "elevon": -0.4
    },
    {
     "kmh": 95,
     "CL": 0.38,
     "alpha": 2.0,
     "elevon": 0.5
    }
   ]
  },
  "by": [
   {
    "case": "착지 7.2 km/h, 수평",
    "g": 7.2,
    "stroke": 83.6,
    "sf": 2.0,
    "prop_mm": 92,
    "prop_slide_mm": 28,
    "tail_mm": -246,
    "sf_weak": 2.9
   },
   {
    "case": "착지 7.2 km/h, 3도",
    "g": 7.4,
    "stroke": 114.4,
    "sf": 2.0,
    "prop_mm": 77,
    "prop_slide_mm": 12,
    "tail_mm": -245,
    "sf_weak": 2.4
   },
   {
    "case": "착지 7.2 km/h, 4도",
    "g": 7.2,
    "stroke": 121.9,
    "sf": 2.1,
    "prop_mm": 73,
    "prop_slide_mm": 6,
    "tail_mm": -244,
    "sf_weak": 2.2
   },
   {
    "case": "착지 7.2 km/h, 5도",
    "g": 6.7,
    "stroke": 126.8,
    "sf": 1.4,
    "prop_mm": 69,
    "prop_slide_mm": 0,
    "tail_mm": -250,
    "sf_weak": 1.4
   },
   {
    "case": "처음 힘까지 10 % 약하면, 3도",
    "g": 5.9,
    "stroke": 118.7,
    "sf": 2.7,
    "prop_mm": 73,
    "prop_slide_mm": 6,
    "tail_mm": -244,
    "sf_weak": 2.7
   },
   {
    "case": "처음 힘까지 10 % 약하면, 5도",
    "g": 11.8,
    "stroke": 129.0,
    "sf": 1.0,
    "prop_mm": 65,
    "prop_slide_mm": -6,
    "tail_mm": -256,
    "sf_weak": 1.0
   }
  ],
  "perf": {
   "vmax_13x65E_fair": 93,
   "vmax_13x65E_bare": 80,
   "vmax_13x8E_fair": 104,
   "vmax_13x8E_bare": 88,
   "vmax_12x6E_fair": 84,
   "vmax_12x6E_bare": 71
  },
  "rows": [
   {
    "prop": "13x65E",
    "kmh": 70,
    "rpm": 9535,
    "thrust_N": 18.3,
    "amp_full": 27.8,
    "drag_fair": 8.0,
    "climb_fair": 2.9,
    "amp_level_fair": 12.2,
    "drag_bare": 12.9,
    "climb_bare": 1.5,
    "amp_level_bare": 19.9
   },
   {
    "prop": "13x8E",
    "kmh": 70,
    "rpm": 9178,
    "thrust_N": 23.3,
    "amp_full": 36.7,
    "drag_fair": 8.0,
    "climb_fair": 4.2,
    "amp_level_fair": 11.6,
    "drag_bare": 12.9,
    "climb_bare": 2.9,
    "amp_level_bare": 19.4
   },
   {
    "prop": "12x6E",
    "kmh": 70,
    "rpm": 9843,
    "thrust_N": 13.5,
    "amp_full": 20.1,
    "drag_fair": 8.0,
    "climb_fair": 1.5,
    "amp_level_fair": 12.4,
    "drag_bare": 12.9,
    "climb_bare": 0.1,
    "amp_level_bare": 20.2
   }
  ]
 }
};
