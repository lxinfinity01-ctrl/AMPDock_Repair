"""Adapter contract only. No real docking engine is integrated during P0-P3."""
from abc import ABC, abstractmethod

class EngineUnavailable(RuntimeError): pass

class EngineAdapter(ABC):
    engine_id="abstract"
    @abstractmethod
    def check_installation(self): pass
    @abstractmethod
    def validate_input(self,task): pass
    @abstractmethod
    def prepare_input(self,task): pass
    @abstractmethod
    def run(self,task): pass
    @abstractmethod
    def parse_output(self,task): pass
    @abstractmethod
    def validate_output(self,task): pass

class UnavailableEngine(EngineAdapter):
    engine_id="unconfigured"
    def check_installation(self): return {"status":"ENGINE_UNAVAILABLE","reason":"No installed and verified adapter in P0-P3"}
    def validate_input(self,task): return {"status":"NEEDS_REVIEW","reason":"Engine capabilities and inputs have not been verified"}
    def prepare_input(self,task): raise EngineUnavailable("ENGINE_UNAVAILABLE")
    def run(self,task): raise EngineUnavailable("ENGINE_UNAVAILABLE")
    def parse_output(self,task): raise EngineUnavailable("No engine output exists")
    def validate_output(self,task): return {"valid":False,"reason":"No output or validated engine"}

def get_engine(engine_id):
    return UnavailableEngine()
