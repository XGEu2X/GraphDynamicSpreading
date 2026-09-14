from sage.all import graphs as SageGraph
from sage.all import Graph
import copy
import itertools

def status_to_key(status):
    key = 0
    multiplier = 0
    for s in status:
        key += (3 ** multiplier) * s
        multiplier += 1
    return key

def key_to_status(_key, n):
    states = []
    key = _key
    for i in range(1,n + 1):
        states.append(key % 3)
        key = key // 3
    return states

def mukwembi_transition(G, _status,  R = 2):
    status = copy.deepcopy(_status)
    n = G.order()

    for i in range(n):
        if _status[i] == 0:
            for j in G.neighbors(i):
                if _status[j] == 1:
                    status[i] = 1
                    break
        elif _status[i] == 1:
            status[i] = 2
        else:
            infected = 0
            for j in G.neighbors(i):
                if _status[j] == 1: infected += 1
            if infected >= R:
                status[i] = 1
            else:
                status[i] = 0

    return status

class TransitionGraph:
    def __init__(self, G, R = 2):
        self.n = G.order()
        self.G = G                                          #Sage graph
        self.R = R                                          #Reinfection parameter
        self.SpGInfo = dict()    #Next Neighbor, Connected Component
        self.connectedCompCounter = 0                       #Next number to assign

    def is_filled(self, key):
        return key in self.SpGInfo

    def expand_from(self, status):
        currentKey = status_to_key(status)
        if self.is_filled(currentKey): return

        nextStatus = mukwembi_transition(self.G, status, R = self.R)
        nextKey = status_to_key(nextStatus)
        self.SpGInfo[currentKey] = [-1, -1]
        self.SpGInfo[currentKey][0] = nextKey
        visited = {currentKey}

        currentStatus = nextStatus
        currentKey = nextKey

        while (not self.is_filled(currentKey)) and (not currentKey in visited):
            nextStatus = mukwembi_transition(self.G, currentStatus, R = self.R)
            nextKey = status_to_key(nextStatus)
            self.SpGInfo[currentKey] = [-1, -1]
            self.SpGInfo[currentKey][0] = nextKey
            visited.add(currentKey)
            currentStatus = nextStatus
            currentKey = nextKey

        componentId = self.connectedCompCounter
        if self.SpGInfo[currentKey][1] != -1:
            componentId = self.SpGInfo[currentKey][1]
        else:
            self.connectedCompCounter += 1
        for key in visited:
            self.SpGInfo[key][1] = componentId

        return

    def build_all_transitions(self):
        for status in itertools.product([0, 1], repeat=self.n):
            self.expand_from(list(status))
        return

def it_extincts(G, R):
    TG = TransitionGraph(G, R)
    n = G.order()
    for status in itertools.product([0, 1], repeat=n):
        TG.expand_from(list(status))
        if TG.connectedCompCounter > 1:
            return False
    return True

def time_to_extinction(G, _status, R):
    result = 0
    status = copy.deepcopy(_status)
    while not max(status) == 0:
        status = mukwembi_transition(G, status, R)
        result += 1
    return result

def hiv(G):
    if G.is_connected():
        maxD = max(G.degree())
        minD = min(G.degree())
        if G.is_bipartite() and (minD == maxD): return maxD + 1
        for R in range(2, maxD + 1):
            if it_extincts(G, R): return R
    return 0

def HIV(G):
    if G.is_connected():
        maxD = max(G.degree())
        minD = min(G.degree())
        if G.is_bipartite() and (minD == maxD): return maxD + 1
        for R in range(2, maxD + 1):
            if it_extincts(G, R): return R
    return 0