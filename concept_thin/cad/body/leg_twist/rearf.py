s=open(__file__.replace('rearf.py','rear.py'),encoding='utf8').read().replace("rear.py','gen.py'","rearf.py','gen.py'")
# same bay, but the twist of the x 344 bolt goes to a cross frame: the bar only hands over the vertical and fore-aft force
s=s.replace("(177,560,192)","(177,0,192)").replace("(9,187,-701)","(9,0,-701)").replace("(328.9,67.5,3.,35.3,(0,-747,0))","(328.9,67.5,3.,35.3,(0,0,0))")
exec(s)
