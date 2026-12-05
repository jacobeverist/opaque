globalID = 0


class CmdDrawThings:
    def __init__(self, robotParam):
        self.robotParam = robotParam
        self.count = 0

    def updateCamera(self, pos, angQuat):
        pass

    def setWalls(self, walls):
        pass

    def renderPoints(self, pnts, color=(0.0, 0.0, 0.0)):
        pass

    def drawPath(self, pnts, color=(0.0, 0.0, 0.0)):
        pass

    def drawPoints(self, pnts, color=(0.0, 0.0, 0.0)):
        pass

    def render(self):
        pass

    def saveView(self, filename):
        pass
